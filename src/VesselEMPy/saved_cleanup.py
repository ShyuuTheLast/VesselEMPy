#!/usr/bin/env python3
"""Run opt-in direct-distance stud cleanup on a saved thinning skeleton."""
import json
import os
from pathlib import Path
import time

import fill_voids
import h5py
import networkx as nx
import numpy as np
import yaml

from .io import digest_file, load_arrays, save_arrays, validate_skeleton, write_json
from .stud_cleanup import prune_studs_direct
from .volume_estimation import close_physical
from .profiling import peak_rss_gib


def topology(g):
    components = nx.number_connected_components(g)
    return dict(nodes=g.number_of_nodes(), edges=g.number_of_edges(), components=components,
        endpoints=sum(d == 1 for _, d in g.degree), junctions=sum(d > 2 for _, d in g.degree),
        cycle_rank=g.number_of_edges() - g.number_of_nodes() + components)


def export_skeletons(directory, data, keep, offset):
    from cloudvolume import Skeleton
    directory.mkdir()
    attrs=[dict(id='radius',data_type='float32',num_components=1),
           dict(id='original_node_id',data_type='uint32',num_components=1)]
    info={'@type':'neuroglancer_skeletons','transform':[1,0,0,0,0,1,0,0,0,0,1,0],
          'vertex_attributes':attrs}
    write_json(directory/'info',info)
    remaining=np.zeros(len(data['vertices']),bool);remaining[keep]=True
    live=remaining[data['edges']].all(1)
    outputs={}
    for label,select in [(1,live),(2,~live)]:
        edges=data['edges'][select]
        if label == 1:
            # A valid saved skeleton can include isolated vertices. Retain them
            # in the display as well as in the NPZ and original-node mapping.
            nodes = keep
            remap = np.full(len(data['vertices']), -1, dtype=np.int64)
            remap[nodes] = np.arange(len(nodes))
            inverse = remap[edges].ravel()
        else:
            nodes,inverse=np.unique(edges,return_inverse=True)
        skel=Skeleton(vertices=(data['vertices'][nodes,::-1]+offset).astype(np.float32),
            edges=inverse.reshape(-1,2).astype(np.uint32),radii=data['radius'][nodes].astype(np.float32),
            segid=label,space='physical',extra_attributes=attrs)
        skel.original_node_id=nodes.astype(np.uint32)
        raw=skel.to_precomputed();(directory/str(label)).write_bytes(raw)
        check=Skeleton.from_precomputed(raw,vertex_attributes=attrs)
        assert np.array_equal(check.original_node_id,nodes)
        assert np.array_equal(check.edges,inverse.reshape(-1,2))
        assert np.array_equal(check.vertices,(data['vertices'][nodes,::-1]+offset).astype(np.float32))
        assert np.array_equal(check.radii,data['radius'][nodes].astype(np.float32))
        outputs[str(label)]=dict(name='cleaned skeleton' if label==1 else 'removed studs with attachment nodes',
            nodes=len(nodes),edges=len(edges),bytes=len(raw),readback_verified=True)
    write_json(directory.parent/'skeleton_legend.json',dict(coordinates='global XYZ nm',
        offset_xyz_nm=offset.tolist(),segments=[dict(id=1,name='cleaned skeleton',color='#35a78d'),
        dict(id=2,name='removed studs',color='#e34c75')]))
    return outputs


def prune_saved_studs(source_run, destination, *, offset_xyz_nm=(0, 0, 0)):
    """Clean a saved thinning run into a new directory and return its report.

    Recreates the recorded preparation. Only terminal chains are candidates;
    source arrays, surviving coordinates/radii and cycles are preserved.
    """
    source_run = Path(source_run).resolve()
    out = Path(destination).resolve()
    offset_xyz_nm = np.asarray(offset_xyz_nm, dtype=float)
    if offset_xyz_nm.shape != (3,) or not np.isfinite(offset_xyz_nm).all():
        raise ValueError("offset_xyz_nm must contain three finite XYZ values")
    if not source_run.is_dir():
        raise FileNotFoundError(f"Source run does not exist: {source_run}")
    if out.exists():raise FileExistsError('Use a new output directory to preserve earlier runs')
    out.mkdir(parents=True)
    started=time.perf_counter()
    def progress(stage,**values):
        record=dict(stage=stage,elapsed_seconds=time.perf_counter()-started,
            peak_rss_gib=peak_rss_gib(),**values)
        write_json(out/'status.json',record)
        print(json.dumps(record),flush=True)
    try:
        cfg=yaml.safe_load((source_run/'resolved-config.yaml').read_text())
        original_report=json.loads((source_run/'skeleton-thinning.json').read_text())
        options=cfg['skeleton']['thinning'];spacing=np.asarray(cfg['input']['voxel_size_nm'],float)
        source=source_run/'skeleton.npz';source_hash=digest_file(source)
        data=validate_skeleton(load_arrays(source))
        shape=np.array(original_report['cropped_shape']);offset=np.array(original_report['offset_zyx_voxels'])
        full_shape=np.array(original_report['original_shape']);origin=offset*spacing
        closing=float(options['closing_radius_nm'])
        if int(np.floor(closing/spacing[0]))!=0:
            raise ValueError('Slab preparation requires a closing footprint one voxel thick in Z')
        allocation=os.environ.get('SLURM_MEM_PER_NODE')
        estimate_gib=float(np.prod(shape))/1024**3*2+8
        if allocation and estimate_gib>float(allocation)/1024*.85:
            raise MemoryError('Estimated mask/graph memory does not fit this allocation with reserve')
        write_json(out/'plan.json',dict(source_skeleton=str(source.resolve()),source_sha256=source_hash,
            criterion='terminal endpoint-to-junction Euclidean distance < prune_factor * unchanged junction_yardstick + voxel diagonal',
            prune_factor=options['prune_factor'],spacing_zyx_nm=spacing.tolist(),
            preparation=dict(closing_radius_nm=closing,fill_holes=options['fill_holes'],
                             source_crop_shape=shape.tolist(),source_crop_offset_zyx=offset.tolist()),
            protect_face_tips=options.get('protect_face_tips',False),extra_whole_path_gate=False,
            scope='Only terminal chain deletion; no junction merging, new thinning, radius recomputation, loop opening, classification or mask projection.',
            graph_node_ids='Removal log and node mapping refer to the original saved skeleton node IDs.',
            offset_xyz_nm=offset_xyz_nm.tolist()))
        progress('prepare_mask',estimated_working_gib=estimate_gib,pid=os.getpid())
        mask=np.empty(tuple(shape),np.uint8);original_count=added=0
        with h5py.File(cfg['input']['path'],'r') as f:
            ds=f[cfg['input']['dataset']]
            assert tuple(ds.shape)==tuple(full_shape)
            for z in range(0,int(shape[0]),16):
                stop=min(z+16,int(shape[0]))
                sl=(slice(z+offset[0],stop+offset[0]),slice(offset[1],offset[1]+shape[1]),slice(offset[2],offset[2]+shape[2]))
                block=np.isin(ds[sl],cfg['input']['labels']).astype(np.uint8)
                original_count+=int(np.count_nonzero(block))
                if closing:
                    block,report=close_physical(block,spacing,closing);added+=report['added_voxels']
                mask[z:stop]=block
                if z%64==0 or stop==shape[0]:progress('prepare_mask',z_completed=int(stop),z_total=int(shape[0]))
        del block
        filled=0
        if options['fill_holes']:
            progress('fill_enclosed_holes')
            mask,filled=fill_voids.fill(mask,in_place=True,return_fill_count=True)
        assert original_count==original_report['original_foreground']
        assert added==original_report.get('closing',{}).get('added_voxels',0)
        assert int(filled)==original_report.get('filled_voxels',0)
        prepared=dict(original_foreground=original_count,closing_added_voxels=added,
                      filled_voxels=int(filled),matches_source_counts=True)
        write_json(out/'mask_preparation.json',prepared)
        progress('build_graph',preparation=prepared)
        g=nx.Graph()
        g.add_nodes_from((i,dict(nm=p-origin)) for i,p in enumerate(data['vertices']))
        lengths=np.linalg.norm(data['vertices'][data['edges'][:,0]]-data['vertices'][data['edges'][:,1]],axis=1)
        g.add_edges_from((int(a),int(b),dict(length=float(d))) for (a,b),d in zip(data['edges'],lengths))
        del lengths
        before=topology(g)
        protected=set()
        if options.get('protect_face_tips',False):
            position=data['vertices']/spacing
            protected={n for n,d in g.degree if d==1 and ((position[n]<2)|(position[n]>full_shape-3)).any()}
            del position
        progress('prune_studs',before=before,protected_tips=len(protected))
        with (out/'removals.jsonl').open('w') as log:
            def emit(record):
                log.write(json.dumps(record)+'\n')
                if record['event']=='round_complete':
                    log.flush();progress('prune_studs',**record)
            cleanup=prune_studs_direct(g,data['radius'],float(options['prune_factor']),mask,spacing,protected,emit=emit)
        del mask
        after=topology(g)
        assert before['components']==after['components']
        assert before['cycle_rank']==after['cycle_rank']
        keep=np.array(sorted(g.nodes),np.int64)
        assert len(data['vertices'])-len(keep)==cleanup['removed_nodes']
        old_to_new=np.full(len(data['vertices']),-1,np.int64);old_to_new[keep]=np.arange(len(keep))
        retained_edges=(old_to_new[data['edges']]>=0).all(1)
        clean=dict(vertices=data['vertices'][keep],radius=data['radius'][keep],
                   object_id=data['object_id'][keep],edges=old_to_new[data['edges'][retained_edges]])
        assert len(clean['edges'])==after['edges']
        validate_skeleton(clean)
        progress('save_skeleton',after=after)
        save_arrays(out/'skeleton.npz',**clean)
        np.savez_compressed(out/'node_mapping.npz',original_node_ids=keep,old_to_new=old_to_new)
        np.save(out/'removed_node_ids.npy',np.flatnonzero(old_to_new<0))
        del g
        written=load_arrays(out/'skeleton.npz')
        for key,value in clean.items():assert np.array_equal(written[key],value)
        del written
        progress('export_precomputed_skeletons')
        exported=export_skeletons(out/'precomputed_skeletons',data,keep,np.array(offset_xyz_nm.tolist()))
        assert digest_file(source)==source_hash
        report=dict(status='complete',source_skeleton=str(source.resolve()),source_sha256=source_hash,
            output_sha256=digest_file(out/'skeleton.npz'),before=before,after=after,cleanup=cleanup,
            preparation=prepared,precomputed_skeletons=exported,source_unchanged=True,
            preserved_vertex_coordinates_and_radii=True,components_and_cycle_rank_preserved=True,
            seconds=time.perf_counter()-started,peak_rss_gib=peak_rss_gib())
        write_json(out/'report.json',report);progress('complete',report='report.json',before=before,after=after)
        return report
    except BaseException as error:
        progress('failed',error=repr(error));raise
