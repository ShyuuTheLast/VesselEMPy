#!/usr/bin/env python3
"""Test averaged junction positions and replacement radii without editing a graph.

Connected radius-neighbor groups use original radii, not newly measured radii.
Local mask preparation is certified against the recorded global hole-fill count
and independently checked against the cached EDT at every member junction.
"""
from VesselEMPy.research_paths import research_path
import argparse
from collections import Counter
import itertools
import json
from pathlib import Path
import resource
import time

import cc3d
import edt
import fill_voids
import h5py
import networkx as nx
import numpy as np
from scipy.ndimage import binary_dilation,map_coordinates
from scipy.spatial import cKDTree,distance

from VesselEMPy.io import digest_file,load_arrays
from VesselEMPy.volume_estimation import close_physical
from VesselEMPy.analysis_io import write_json
from VesselEMPy.analysis_io import table

PAPER=research_path('paper')
RUN=PAPER/'analysis/cleaned_classification_k2_k3_2026-11-07/graph'
CLEANUP=PAPER/'analysis/stud_cleanup_direct_2026-11-07'
SOURCE=research_path('shared') / 'pipeline-thinning/mouse_full'
MASK=research_path('shared') / 'mouse-full/mouse_full_lcc.h5'
SPACING=np.array([1280.,256.,256.]);OFFSET=np.array([282112.,245760.,316160.])
OUTPUT=PAPER/'analysis/junction_centroid_radius_probe_2026-11-08'


def nearest_background(mask,queries,spacing):
    """Exact nearest background-center distance for queries inside the mask.

One nearest background center lies on its 26-neighbor boundary with foreground;
restricting the tree to this boundary avoids storing the large exterior volume.
"""
    surface=binary_dilation(mask,structure=np.ones((3,3,3),bool))&~mask.astype(bool)
    voxels=np.argwhere(surface)
    if not len(voxels):return None
    tree=cKDTree(voxels*spacing)
    distances,indices=tree.query(queries,workers=1)
    return distances,voxels[indices]


def measure(ds,points,radii,spacing,closing,domain_lo,domain_hi,global_filled_voxels,*,return_patch=False):
    center=points.mean(0);grid=center/spacing
    corner_indices=np.array(list(itertools.product(*[(int(np.floor(x)),int(np.ceil(x))) for x in grid])))
    corner_indices=np.unique(corner_indices,axis=0)
    corner_indices=np.minimum(np.maximum(corner_indices,domain_lo),domain_hi-1)
    queries=np.vstack([center,points,corner_indices*spacing])
    base_margin=max(2*float(radii.max())+2*float(spacing.max()),6000.)
    halo=2*np.floor(closing/spacing).astype(int)
    for attempt in range(8):
        margin=base_margin*2**attempt
        lo=np.maximum(domain_lo,np.floor(points.min(0)/spacing-margin/spacing).astype(int))
        hi=np.minimum(domain_hi,np.ceil(points.max(0)/spacing+margin/spacing).astype(int)+1)
        read_lo=np.maximum(domain_lo,lo-halo);read_hi=np.minimum(domain_hi,hi+halo)
        source=np.asarray(ds[tuple(slice(a,b) for a,b in zip(read_lo,read_hi))]==1,dtype=np.uint8)
        closed,_=close_physical(source,spacing,closing) if closing else (source.copy(),None)
        core=tuple(slice(a,b) for a,b in zip(lo-read_lo,hi-read_lo))
        raw=source[core].astype(bool);closed=closed[core].copy()
        prepared,filled=fill_voids.fill(closed,in_place=False,return_fill_count=True)
        assert filled<=global_filled_voxels,'Local fill exceeds recorded global total'
        prepared=prepared.astype(bool)
        relative=queries-lo*spacing
        nearest=nearest_background(prepared,relative,spacing)
        if nearest is None:continue
        distances,bg=nearest
        # Anything outside the patch is farther than the nearest included background.
        bounds=np.full_like(relative,np.inf)
        for axis in range(3):
            if lo[axis]>domain_lo[axis]:bounds[:,axis]=np.minimum(bounds[:,axis],relative[:,axis]+spacing[axis])
            if hi[axis]<domain_hi[axis]:bounds[:,axis]=np.minimum(bounds[:,axis],(hi[axis]-lo[axis])*spacing[axis]-relative[:,axis])
        bounded=distances<bounds.min(1)-1e-6
        components=cc3d.connected_components(~prepared,connectivity=6)
        sizes=np.bincount(components.ravel())
        nearest_components=components[tuple(bg.T)]
        # Every genuine globally enclosed component has <= the TOTAL globally
        # filled voxels (3426 for this source). Larger local connected background
        # components therefore prove the nearest background survives global fill.
        certified=sizes[nearest_components]>global_filled_voxels
        exterior_ids=set()
        for axis in range(3):
            for side,at_boundary in [(0,lo[axis]==domain_lo[axis]),(-1,hi[axis]==domain_hi[axis])]:
                if at_boundary:
                    face=[slice(None)]*3;face[axis]=side
                    exterior_ids.update(map(int,np.unique(components[tuple(face)])))
        exterior_ids.discard(0)
        certified|=np.isin(nearest_components,list(exterior_ids))
        member_error=np.abs(distances[1:1+len(points)]-radii)
        member_matches=np.all(member_error<=.01+1e-6*np.abs(radii))
        if not bounded.all() or not certified.all() or not member_matches:continue
        raw_nearest=nearest_background(raw,relative,spacing)
        if raw_nearest is None:continue
        raw_distances,_=raw_nearest
        rounded=np.rint(grid).astype(int)-lo
        inside_raw=bool(raw[tuple(rounded)]);inside_prepared=bool(prepared[tuple(rounded)])
        field=edt.edt(np.ascontiguousarray(prepared,dtype=np.uint8),anisotropy=tuple(spacing),black_border=False,parallel=1)
        member_ix=np.rint(points/spacing).astype(int)-lo
        edt_error=np.abs(field[tuple(member_ix.T)]-radii)
        assert np.all(edt_error<=.01+1e-6*np.abs(radii))
        index=(center/spacing-lo)[:,None]
        interpolated=float(map_coordinates(field,index,order=1,mode='nearest')[0])
        result=dict(centroid_global_xyz_nm=(center[::-1]+OFFSET).tolist(),
            centroid_local_zyx_nm=center.tolist(),centroid_in_original_mask=inside_raw,centroid_in_prepared_mask=inside_prepared,
            raw_mask_radius_at_fractional_centroid_um=float(raw_distances[0]/1000) if inside_raw else 0.,
            prepared_radius_at_fractional_centroid_um=float(distances[0]/1000) if inside_prepared else 0.,
            prepared_interpolated_edt_radius_um=interpolated/1000,
            prepared_nearest_voxel_edt_radius_um=float(field[tuple(rounded)]/1000),
            centroid_snap_distance_um=float(np.linalg.norm(np.rint(grid)*spacing-center)/1000),
            old_radius_mean_um=float(radii.mean()/1000),old_radius_median_um=float(np.median(radii)/1000),
            old_radius_min_um=float(radii.min()/1000),old_radius_max_um=float(radii.max()/1000),
            old_radius_sum_um=float(radii.sum()/1000),
            fractional_radius_over_mean_old=float(distances[0]/radii.mean()),
            cached_member_radius_max_abs_error_nm=float(member_error.max()),
            cached_member_edt_max_abs_error_nm=float(edt_error.max()),
            nearest_background_components_proven_exterior=True,crop_boundary_distance_check=True,
            patch_shape_zyx=list(prepared.shape),patch_bounds_zyx_voxels=[lo.tolist(),hi.tolist()],
            crop_expansions=attempt,local_filled_voxels=int(filled),
            minimum_certified_background_component_voxels=int(sizes[nearest_components].min()))
        if return_patch:return result,dict(raw=raw,prepared=prepared,lo=lo,center=center)
        return result
    raise RuntimeError(f'Could not certify local radius near {(center[::-1]+OFFSET).tolist()}')


def self_check():
    """Check local reconstruction against a whole synthetic prepared volume."""
    spacing=np.array([1280.,256.,256.]);shape=(21,79,83)
    zz,yy,xx=np.indices(shape);mask=(((zz-10)/5)**2+((yy-39)/22)**2+((xx-41)/24)**2<=1).astype(np.uint8)
    mask[10,39,41]=0
    closed,_=close_physical(mask,spacing,512.)
    prepared,filled=fill_voids.fill(closed,in_place=False,return_fill_count=True)
    field=edt.edt(prepared,anisotropy=spacing,black_border=False,parallel=1)
    indices=np.array([[10,37,38],[11,40,43],[10,41,42]])
    points=indices*spacing;radii=field[tuple(indices.T)].astype(float)
    result=measure(mask,points,radii,spacing,512.,np.zeros(3,int),np.array(shape),int(filled))
    center=points.mean(0);background=np.argwhere(prepared==0)*spacing
    exact=np.linalg.norm(background-center,axis=1).min()/1000
    assert np.isclose(result['prepared_radius_at_fractional_centroid_um'],exact,atol=1e-9)
    assert result['centroid_in_prepared_mask']
    return dict(full_volume_synthetic_radius_exact=True,fractional_center_checked=True,cached_member_edt_checked=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,default=OUTPUT)
    args=parser.parse_args();out=args.output
    if out.exists():raise FileExistsError('Use a new output directory')
    out.mkdir(parents=True);start=time.perf_counter();checks=self_check()
    source_report=json.loads((SOURCE/'skeleton-thinning.json').read_text())
    domain_lo=np.asarray(source_report['offset_zyx_voxels']);domain_hi=domain_lo+source_report['cropped_shape']
    closing=source_report['closing']['radius_nm'];fill_bound=source_report['filled_voxels']
    graph_hash=digest_file(RUN/'graph.npz');data=load_arrays(RUN/'graph.npz')
    vertices,radii,edges=data['vertices'],data['radius'],data['edges']
    degree=np.bincount(edges.ravel(),minlength=len(vertices));jids=np.flatnonzero(degree>2)
    branches=json.loads((RUN/'branches.json').read_text())
    with np.load(CLEANUP/'node_mapping.npz') as f:original_ids=f['original_node_ids']
    pairs=[];candidate=nx.Graph()
    for b in branches:
        a,z=b['nodes'][0],b['nodes'][-1]
        if a==z or degree[a]<=2 or degree[z]<=2:continue
        chord=float(np.linalg.norm(vertices[a]-vertices[z]))
        if chord<=max(radii[a],radii[z]):
            candidate.add_edge(a,z);pairs.append(dict(branch_id=b['id'],a=a,b=z,chord_um=chord/1000,path_um=b['length_nm']/1000))
    groups=sorted(nx.connected_components(candidate),key=lambda ns:min(ns))
    plan=dict(source_graph=str(RUN/'graph.npz'),source_graph_sha256=graph_hash,
        scope='Diagnostic proposals only; no nodes/edges/attributes moved, merged, or reclassified; no dense segmentation.',
        grouping='Directly connected by one topological branch and endpoint chord <= max(original node radii); connected components of those eligible pairs. No one-ball containment or clique gate.',
        position='Unweighted arithmetic mean of member JUNCTION positions; degree-two interior samples do not influence the mean.',
        radius='Recompute physical distance at the fractional centroid to the nearest background voxel center, using the same prepared-mask convention as cached node EDT; compare raw mask, interpolated EDT, nearest-voxel EDT, and old-radius summaries.',
        feedback='Groups fixed using original radii; a new radius never expands the candidate group during this test.',
        mask_preparation=dict(closing_radius_nm=closing,global_filled_voxels=fill_bound,domain_lo=domain_lo,domain_hi=domain_hi),
        local_certificate='Closing has its full dependency halo. Local filled holes are globally enclosed. A nearest background component larger than the known TOTAL global filled-voxel count cannot be a globally filled hole. True domain-edge components are exterior. Nearest background lies closer than every unobserved crop region. Check every member against cached EDT.',
        membership='Nearest-voxel sampling at the fractional centroid, using numpy.rint, consistent with prior probes.',checks=checks)
    write_json(out/'plan.json',plan)
    records=[]
    with h5py.File(MASK,'r',rdcc_nbytes=128*1024**2) as f:
        ds=f['main']
        for i,nodeset in enumerate(groups,1):
            nodes=sorted(nodeset);points=vertices[nodes];radius=radii[nodes]
            pairs_here=[p for p in pairs if p['a'] in nodeset and p['b'] in nodeset]
            internal=[b for b in branches if b['nodes'][0] in nodeset and b['nodes'][-1] in nodeset]
            diameter=float(distance.pdist(points).max()/1000)
            result=measure(ds,points,radius,SPACING,closing,domain_lo,domain_hi,fill_bound)
            record=dict(group_id=i,junction_count=len(nodes),node_ids=nodes,original_node_ids=original_ids[nodes].tolist(),
                original_junction_xyz_nm=(points[:,::-1]+OFFSET).tolist(),old_junction_radii_um=(radius/1000).tolist(),
                candidate_branch_ids=[p['branch_id'] for p in pairs_here],internal_branch_ids=[b['id'] for b in internal],
                internal_branch_cycle_rank=len(internal)-len(nodes)+1,diameter_um=diameter,
                candidate_path_straightness_min=min(p['chord_um']/p['path_um'] for p in pairs_here),
                candidate_link_max_path_um=max(p['path_um'] for p in pairs_here),**result)
            records.append(record)
            if i%25==0 or i==len(groups):
                progress=dict(stage='measure',groups_completed=i,groups_total=len(groups),seconds=time.perf_counter()-start)
                write_json(out/'status.json',progress);print(json.dumps(progress),flush=True)
        # The previously inspected broad junction is probed separately even if
        # pruning has moved its endpoints outside the literal radius-neighbor rule.
        branch=next(b for b in branches if b['id']==11660);nodes=[branch['nodes'][0],branch['nodes'][-1]]
        manual=dict(name='User example 2: current two outer junctions',branch_id=11660,node_ids=nodes,
            original_node_ids=original_ids[nodes].tolist(),junction_count=2,
            original_junction_xyz_nm=(vertices[nodes,::-1]+OFFSET).tolist(),old_junction_radii_um=(radii[nodes]/1000).tolist(),
            chord_um=float(np.linalg.norm(vertices[nodes[0]]-vertices[nodes[1]])/1000),
            automatic_candidate=bool(np.linalg.norm(vertices[nodes[0]]-vertices[nodes[1]])<=radii[nodes].max()),
            **measure(ds,vertices[nodes],radii[nodes],SPACING,closing,domain_lo,domain_hi,fill_bound))
    write_json(out/'groups.json',records);write_json(out/'manual_example_2.json',manual)
    scalar=[]
    for row in records:
        p=row['centroid_global_xyz_nm']
        scalar.append({**{k:v for k,v in row.items() if not isinstance(v,(list,dict))},
            'centroid_x_nm':p[0],'centroid_y_nm':p[1],'centroid_z_nm':p[2],
            'original_node_ids':';'.join(map(str,row['original_node_ids']))})
    table(out/'centroid_radius_proposals.csv',scalar)
    def distribution(values):
        values=np.asarray(values);return dict(min=float(values.min()),p5=float(np.percentile(values,5)),median=float(np.median(values)),p95=float(np.percentile(values,95)),max=float(values.max()))
    new=np.array([r['prepared_radius_at_fractional_centroid_um'] for r in records]);old=np.array([r['old_radius_mean_um'] for r in records])
    summary=dict(junctions=len(jids),candidate_pairs=len(pairs),groups=len(records),junctions_grouped=len(candidate),
        group_sizes=Counter(r['junction_count'] for r in records),
        centroids_inside_original_mask=sum(r['centroid_in_original_mask'] for r in records),
        centroids_inside_prepared_mask=sum(r['centroid_in_prepared_mask'] for r in records),
        new_radius_um=distribution(new),old_mean_radius_um=distribution(old),new_radius_over_mean_old=distribution(new/old),
        absolute_radius_change_from_old_mean_um=distribution(np.abs(new-old)),
        relative_difference_over_10_percent=int(np.sum(np.abs(new/old-1)>.1)),
        interpolation_abs_error_um=distribution([abs(r['prepared_interpolated_edt_radius_um']-r['prepared_radius_at_fractional_centroid_um']) for r in records]),
        snapping_abs_error_um=distribution([abs(r['prepared_nearest_voxel_edt_radius_um']-r['prepared_radius_at_fractional_centroid_um']) for r in records]),
        raw_vs_prepared_abs_difference_um=distribution([abs(r['raw_mask_radius_at_fractional_centroid_um']-r['prepared_radius_at_fractional_centroid_um']) for r in records]),
        max_cached_member_radius_error_nm=max(r['cached_member_radius_max_abs_error_nm'] for r in records),
        max_crop_expansions=max(r['crop_expansions'] for r in records),
        groups_with_internal_cycles=sum(r['internal_branch_cycle_rank']>0 for r in records),
        max_group_diameter_um=max(r['diameter_um'] for r in records),
        manual_example_2=manual,graph_sha256=graph_hash,checks=checks,
        seconds=time.perf_counter()-start,peak_rss_gib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**2)
    assert digest_file(RUN/'graph.npz')==graph_hash
    write_json(out/'summary.json',summary);write_json(out/'status.json',dict(status='complete',seconds=summary['seconds']))
    print(json.dumps({k:v for k,v in summary.items() if k!='manual_example_2'}),flush=True)


if __name__=='__main__':main()
