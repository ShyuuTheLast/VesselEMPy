"""Project a branch class table through a verified, saved branch-ID volume.

The nearest-seed ownership calculation is already encoded in the branch volume:
class_volume = branch_to_class[branch_volume]. No class-order cleanup is applied.
"""
import csv
import json
import os
from pathlib import Path
import re
import time

import h5py
import numpy as np
import yaml

from .io import digest_file, load_arrays, save_arrays, write_json


def class_lookup(path, branch_ids, column='class_id'):
    ids = np.asarray(branch_ids,dtype=np.int64)
    if len(set(ids.tolist())) != len(ids) or not len(ids) or np.any(ids<=0):
        raise ValueError('Branch IDs must be unique positive integers')
    lut = np.zeros(int(ids.max())+1,dtype=np.uint32)
    seen = set(); names = {}
    with Path(path).open(newline='') as stream:
        reader = csv.DictReader(stream)
        if not {'branch_id',column}.issubset(reader.fieldnames or []):
            raise ValueError(f'Class CSV requires branch_id and {column} columns')
        for row in reader:
            bid,label = int(row['branch_id']),int(row[column])
            if bid in seen:raise ValueError(f'Duplicate branch ID {bid}')
            if bid not in ids:raise ValueError(f'Unknown branch ID {bid}')
            if not 0<label<=np.iinfo(np.uint32).max:raise ValueError('Class IDs must be positive uint32; zero is background')
            seen.add(bid);lut[bid]=label
            name=row.get('class_name') or str(label)
            if label in names and names[label]!=name:raise ValueError('Each class ID must have a consistent class_name')
            names[label]=name
    if seen!=set(ids.tolist()):raise ValueError('Class table must cover every branch exactly once')
    return lut,names


def attach_attribute(graph, lut, name):
    if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*',name) or name in graph or name=='schema_version':
        raise ValueError('Attribute must be a new simple identifier, without replacing graph fields')
    owners=np.asarray(graph['branch'])
    if owners.shape!=(len(graph['vertices']),) or owners.dtype.kind not in 'iu' or np.any(owners<0) or owners.max()>=len(lut):
        raise ValueError('Graph branch ownership does not match the class table')
    result=dict(graph)
    result[name]=lut[owners]
    return result


def export_skeletons(directory, graph, branches, lut, offset_xyz_nm, attribute):
    from cloudvolume import Skeleton
    directory.mkdir()
    attrs=[dict(id='radius',data_type='float32',num_components=1),
           dict(id=attribute,data_type='uint32',num_components=1)]
    write_json(directory/'info',{'@type':'neuroglancer_skeletons','transform':[1,0,0,0,0,1,0,0,0,0,1,0],
        'vertex_attributes':attrs})
    counts={}
    for label in np.unique(lut[lut>0]):
        pieces=[]
        for branch in branches:
            if lut[branch['id']]!=label:continue
            nodes=np.asarray(branch['nodes'],dtype=np.int64)
            pieces.append(np.column_stack([nodes[:-1],nodes[1:]]))
        edges=np.concatenate(pieces)
        nodes,inverse=np.unique(edges,return_inverse=True)
        skel=Skeleton(vertices=(graph['vertices'][nodes,::-1]+offset_xyz_nm).astype(np.float32),
            edges=inverse.reshape(-1,2).astype(np.uint32),radii=graph['radius'][nodes].astype(np.float32),
            segid=int(label),space='physical',extra_attributes=attrs)
        setattr(skel,attribute,np.full(len(nodes),label,np.uint32))
        (directory/str(int(label))).write_bytes(skel.to_precomputed())
        counts[str(int(label))]=dict(vertices=len(nodes),edges=len(edges))
    return counts


def project_classes(source_run, class_table, destination, *, attribute='vessel_class',
                    column='class_id', precomputed=False, voxel_offset_xyz=(0,0,0),
                    expected_graph_sha256=None, legend=None, chunk_xyz=(256,256,32), workers=1):
    if not isinstance(workers, int) or isinstance(workers, bool) or workers < 1:
        raise ValueError('workers must be a positive integer')
    if workers > 1:
        from .class_projection import project_class_variants
        result = project_class_variants(source_run, {'projection': dict(class_table=class_table,
            destination=destination, attribute=attribute, column=column, legend=legend)},
            workers=workers, precomputed=precomputed, voxel_offset_xyz=voxel_offset_xyz,
            expected_graph_sha256=expected_graph_sha256, chunk_xyz=chunk_xyz)
        return result['variants']['projection']
    start=time.perf_counter()
    root=Path(source_run).resolve();table=Path(class_table).resolve();out=Path(destination).resolve()
    if out==root or (out.exists() and any(out.iterdir())):
        raise ValueError('Use a new empty output directory; saved runs are immutable inputs')
    offset=np.asarray(voxel_offset_xyz)
    chunk=np.asarray(chunk_xyz)
    if offset.shape!=(3,) or offset.dtype.kind not in 'iu':raise ValueError('voxel_offset_xyz must contain three integer XYZ offsets')
    if chunk.shape!=(3,) or chunk.dtype.kind not in 'iu' or np.any(chunk<=0):raise ValueError('Invalid XYZ chunk dimensions')
    cfg=yaml.safe_load((root/'resolved-config.yaml').read_text())
    graph_hash=digest_file(root/'graph.npz')
    if expected_graph_sha256 and graph_hash!=expected_graph_sha256:
        raise ValueError('Class table was calculated from a different graph')
    # Verify that branch ownership belongs to the source graph/run; never use a
    # similarly numbered branch volume from another skeleton.
    for stage,files in [('graph',['graph.npz','branches.json']),('segment',['segmentation.h5'])]:
        marker=json.loads((root/(stage+'.stage.json')).read_text())
        if marker.get('status')!='complete':raise ValueError(f'Source {stage} stage is incomplete')
        for name in files:
            if marker.get('artifacts',{}).get(name)!=digest_file(root/name):
                raise ValueError(f'Source artifact hash mismatch: {name}')
    graph=load_arrays(root/'graph.npz');branches=json.loads((root/'branches.json').read_text())
    lut,names=class_lookup(table,[b['id'] for b in branches],column)
    attributed=attach_attribute(graph,lut,attribute)
    spacing=np.asarray(cfg['input']['voxel_size_nm'])
    legend_data=json.loads(Path(legend).read_text()) if legend else {'classes':[dict(id=k,name=v) for k,v in names.items()]}
    legend_ids={int(c['id']) for c in legend_data['classes']}
    if legend_ids!=set(names):raise ValueError('Legend IDs do not match class table')
    out.mkdir(parents=True,exist_ok=True)
    write_json(out/'projection.status.json',dict(status='running',source_run=str(root)))
    save_arrays(out/'graph.npz',**attributed)
    write_json(out/'class_legend.json',legend_data)
    (out/'branch_classes.csv').write_bytes(table.read_bytes())
    cv=None;counts={str(k):0 for k in names};selected=outside=unassigned=0;roundtrip=[]
    temp=out/'segmentation.tmp.h5'
    with h5py.File(root/'segmentation.h5','r',rdcc_nbytes=128*1024**2) as source, \
         h5py.File(cfg['input']['path'],'r') as mask_file, h5py.File(temp,'w') as target:
        ds=source['main'];mask_ds=mask_file[cfg['input']['dataset']]
        if ds.dtype.kind not in 'iu' or ds.attrs.get('attribute')!='branch' or ds.attrs.get('axes')!='ZYX':
            raise ValueError('Source must be a branch-ID volume with ZYX axes')
        if ds.shape!=mask_ds.shape or not np.array_equal(ds.attrs.get('voxel_size_nm'),spacing):
            raise ValueError('Input mask and branch volume shape/spacing mismatch')
        shape=np.array(ds.shape)
        result=target.create_dataset('main',shape=ds.shape,dtype=np.uint32,
            chunks=tuple(np.minimum(shape,[8,128,128])),compression='gzip',compression_opts=1)
        result.attrs.update(dict(attribute=attribute,axes='ZYX',voxel_size_nm=spacing,
            method='lookup_on_saved_branch_volume',source_graph_sha256=graph_hash,
            voxel_offset_xyz=offset))
        if precomputed:
            from cloudvolume import CloudVolume
            pre=out/'precomputed.partial'
            info=CloudVolume.create_new_info(num_channels=1,layer_type='segmentation',data_type='uint32',
                encoding='compressed_segmentation',resolution=spacing[::-1].tolist(),
                voxel_offset=offset.tolist(),volume_size=shape[::-1].tolist(),chunk_size=chunk.tolist(),
                compressed_segmentation_block_size=[8,8,8])
            info['segment_properties']='segment_properties'
            cv=CloudVolume('file://'+str(pre),info=info,compress=False,progress=False,
                parallel=1,cache=False,fill_missing=False,non_aligned_writes=False)
            cv.commit_info()
            properties=pre/'segment_properties';properties.mkdir()
            write_json(properties/'info',{'@type':'neuroglancer_segment_properties',
                'inline':{'ids':[str(k) for k in sorted(names)],
                    'properties':[{'id':'label','type':'label','values':[names[k] for k in sorted(names)]}]}})
        # Slabs align with precomputed chunk depth; bounded working memory.
        for z in range(0,len(ds),int(chunk[2])):
            block=ds[z:z+int(chunk[2])]
            if block.max()>=len(lut) or np.any(block<0):raise ValueError('Branch volume contains unknown IDs')
            foreground=block!=0
            mask=np.isin(mask_ds[z:z+len(block)],cfg['input']['labels'])
            outside+=int(np.count_nonzero(foreground&~mask));unassigned+=int(np.count_nonzero(mask&~foreground))
            selected+=int(mask.sum())
            if outside or unassigned:raise ValueError('Branch volume does not exactly cover the selected input mask')
            values=lut[block]
            del block,mask
            ids,ns=np.unique(values[foreground],return_counts=True)
            for key,n in zip(ids,ns):
                if key==0:raise ValueError('Unmapped foreground branch ID')
                counts[str(int(key))]+=int(n)
            result[z:z+len(values)]=values
            if cv is not None:
                ox,oy,oz=map(int,offset)
                cv[ox:ox+shape[2],oy:oy+shape[1],oz+z:oz+z+len(values)]=np.asfortranarray(values.transpose(2,1,0))
                # Inspect an occupied location and crop edge in each slab.
                occupied=np.argwhere(foreground[::4,::8,::8])
                starts=[np.array([0,0,0])]
                if len(occupied):starts.append(occupied[len(occupied)//2]*[4,8,8])
                for local in starts:
                    stop=np.minimum(np.array(values.shape),local+[4,16,16]);zz,yy,xx=map(int,local);ez,ey,ex=map(int,stop)
                    got=np.asarray(cv[ox+xx:ox+ex,oy+yy:oy+ey,oz+z+zz:oz+z+ez])[...,0].transpose(2,1,0)
                    if not np.array_equal(got,values[zz:ez,yy:ey,xx:ex]):raise ValueError('Precomputed read-back differs from projected labels')
                    roundtrip.append(dict(local_zyx=[z+zz,yy,xx],shape=(stop-local).tolist()))
            print(json.dumps(dict(stage='project_classes',z_completed=min(z+int(chunk[2]),len(ds)),z_total=len(ds),
                foreground=selected,seconds=time.perf_counter()-start)),flush=True)
            del values,foreground
        skeletons=None
        if cv is not None:
            skeletons=export_skeletons(pre/'skeletons',graph,branches,lut,offset*spacing[::-1],attribute)
            cv.info['skeletons']='skeletons';cv.commit_info()
    os.replace(temp,out/'segmentation.h5')
    if cv is not None:os.replace(out/'precomputed.partial',out/'precomputed')
    report=dict(source_run=str(root),source_graph_sha256=graph_hash,
        implementation_sha256=digest_file(Path(__file__)),
        source_branch_volume_sha256=digest_file(root/'segmentation.h5'),class_table_sha256=digest_file(table),
        expected_graph_sha256=expected_graph_sha256,attribute=attribute,method='branch_class_lut[existing_branch_volume]',
        selected_voxels=selected,assigned_nonzero_voxels=sum(counts.values()),nonzero_outside_selection=outside,
        unassigned_selected_voxels=unassigned,voxel_counts=counts,shape_zyx=shape.tolist(),spacing_zyx_nm=spacing.tolist(),
        voxel_offset_xyz=offset.tolist(),sparse_unowned_junction_nodes=int(np.count_nonzero(graph['branch']==0)),
        junction_policy='Sparse shared junctions retain class 0 because no single branch owns them. Dense foreground remains fully assigned by the existing branch ownership map. Per-class skeleton displays share junction vertices.',
        preserved_projection='Reuses original branch-volume point/surface seeds, including their original radius-class-derived ellipsoid selection. No additional class-order corrections or dust filtering.',
        precomputed=bool(precomputed),precomputed_encoding='compressed_segmentation' if precomputed else None,
        precomputed_readback_cutouts=roundtrip,skeletons=skeletons,seconds=time.perf_counter()-start,
        output_sha256={n:digest_file(out/n) for n in ['graph.npz','segmentation.h5','branch_classes.csv']})
    write_json(out/'projection.json',report)
    write_json(out/'projection.status.json',dict(status='complete',seconds=report['seconds']))
    return report
