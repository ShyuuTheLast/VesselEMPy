#!/usr/bin/env python3
"""Strict upper-thick-transverse skeleton CCs, ranked by sum(length * radius).

No label changes, gap bridging, depth propagation, or volume reads. Radius is
the existing branch median. Cached branch voxel counts are a secondary check.
"""
from VesselEMPy.research_paths import research_path
import json
from pathlib import Path
import time

import networkx as nx
import numpy as np
from scipy.stats import spearmanr

from VesselEMPy.attributes import export_skeletons
from VesselEMPy.io import digest_file,load_arrays,save_arrays
from VesselEMPy.analysis_io import write_json
from VesselEMPy.analysis_io import table

PAPER=research_path('paper')
FIT=PAPER/'analysis/cleaned_classification_k2_k3_2026-11-07'
VOLUME_RUN=PAPER/'analysis/cleaned_classification_volume_2026-11-08'
OUT=PAPER/'analysis/upper_transverse_components_2026-11-08'
OFFSET=np.array([282112.,245760.,316160.])
COLORS={1:'#e29b36',2:'#2a9d8f',3:'#7a63ad'}
TAIL='#74848c'


def weighted_quantiles(x,w,quantiles=(.05,.5,.95)):
    order=np.argsort(x);values=np.asarray(x)[order];weights=np.asarray(w)[order]
    return np.interp(np.asarray(quantiles)*weights.sum(),np.cumsum(weights),values)


def main():
    start=time.perf_counter()
    if OUT.exists():raise FileExistsError('Preserve previous inspection; choose a fresh destination')
    OUT.mkdir(parents=True)
    graph_hash=digest_file(FIT/'graph/graph.npz')
    fit_result=json.loads((FIT/'fit_results.json').read_text())
    assert digest_file(FIT/'classification_fit.npz')==fit_result['frozen_sha256']
    graph=load_arrays(FIT/'graph/graph.npz');vertices=graph['vertices']/1000
    branches=json.loads((FIT/'graph/branches.json').read_text())
    with np.load(FIT/'classification_fit.npz') as f:labels=f['hierarchy_k2']
    selected=[b for b in branches if labels[b['id']-1]==2]
    assert len(selected)==133
    write_json(OUT/'plan.json',dict(source_graph=str(FIT/'graph/graph.npz'),source_graph_sha256=graph_hash,
        fit_sha256=fit_result['frozen_sha256'],category_id=2,category='upper_thick_transverse_candidate',
        connectivity='Only edges belonging to class-2 branches. Shared junction endpoints connect those edges, including sparse junction nodes with branch owner zero. No paths through another category.',
        primary_size='S = sum_b(length_um[b] * existing_branch_median_radius_um[b]); units um^2; a size ranking proxy, not literal physical volume.',
        position='S-weighted centerline centroid and 5/50/95 percentiles, plus complete XYZ bounds.',
        scope='Inspection and component skeleton exports only. No dust threshold, relabeling, gap bridging, branch depth, or skeleton/volume edits.',
        volume_access='No HDF5 or precomputed voxel chunks opened. Existing branch-count JSON is only a secondary proxy check.'))
    subset_edges=np.concatenate([np.column_stack([b['nodes'][:-1],b['nodes'][1:]]) for b in selected])
    sg=nx.Graph();sg.add_edges_from(subset_edges.tolist())
    components=list(nx.connected_components(sg))
    node_component={node:i for i,comp in enumerate(components) for node in comp}
    component_branches=[[] for _ in components];branch_data={}
    for b in selected:
        nodes=np.asarray(b['nodes']);ci=node_component[int(nodes[0])]
        assert all(node_component[int(node)]==ci for node in nodes)
        component_branches[ci].append(b['id'])
        pts=vertices[nodes];lengths=np.linalg.norm(np.diff(pts,axis=0),axis=1)
        radius=b['median_radius_nm']/1000;length=b['length_nm']/1000
        assert np.isclose(length,lengths.sum())
        branch_data[b['id']]=dict(length=length,radius=radius,score=length*radius,
            midpoints=(pts[:-1]+pts[1:])/2,weights=lengths*radius)
    # Independently cross-check equivalence to the saved branch-junction graph.
    connectivity=json.loads((FIT/'graph/metrics.json').read_text())['connectivity_edges']
    bg=nx.Graph();bg.add_nodes_from(b['id'] for b in selected)
    bg.add_edges_from((a,b) for a,b in connectivity if labels[a-1]==2 and labels[b-1]==2)
    assert {frozenset(c) for c in nx.connected_components(bg)}=={frozenset(c) for c in component_branches}
    assert len(components)==48
    counts_path=VOLUME_RUN/'branch_run/segmentation.json'
    marker=json.loads((VOLUME_RUN/'branch_run/segment.stage.json').read_text())
    assert marker['artifacts']['segmentation.json']==digest_file(counts_path)
    old_graph_marker=json.loads((VOLUME_RUN/'branch_run/graph.stage.json').read_text())
    assert old_graph_marker['artifacts']['graph.npz']==graph_hash
    voxel_counts=json.loads(counts_path.read_text())['voxel_counts']
    scores=[sum(branch_data[b]['score'] for b in ids) for ids in component_branches]
    order=sorted(range(len(components)),key=lambda i:(-scores[i],min(component_branches[i])))
    total_score=sum(scores);lut=np.zeros(len(branches)+1,np.uint32);records=[];segment_midpoints={};segment_weights={}
    for rank,ci in enumerate(order,1):
        ids=sorted(component_branches[ci]);nodes=np.array(sorted(components[ci]));points=vertices[nodes]
        mid=np.concatenate([branch_data[b]['midpoints'] for b in ids]);w=np.concatenate([branch_data[b]['weights'] for b in ids])
        center=np.average(mid,axis=0,weights=w);xyz_nm=center[::-1]*1000+OFFSET
        lo=points.min(0);hi=points.max(0);q=np.array([weighted_quantiles(mid[:,axis],w) for axis in range(3)])
        voxel_count=sum(voxel_counts.get(str(b),0) for b in ids)
        record=dict(component_id=rank,branch_ids=ids,branches=len(ids),nodes=len(nodes),edges=sum(len(branches[b-1]['nodes'])-1 for b in ids),
            score_length_times_radius_um2=float(scores[ci]),score_fraction=float(scores[ci]/total_score),
            total_length_um=float(sum(branch_data[b]['length'] for b in ids)),
            median_branch_radius_um=float(np.median([branch_data[b]['radius'] for b in ids])),
            length_weighted_radius_um=float(scores[ci]/sum(branch_data[b]['length'] for b in ids)),
            centroid_global_xyz_nm=xyz_nm.tolist(),bounds_global_xyz_nm=[(lo[::-1]*1000+OFFSET).tolist(),(hi[::-1]*1000+OFFSET).tolist()],
            weighted_position_quantiles_local_zyx_um=q.tolist(),
            centroid_y_global_um=float(xyz_nm[1]/1000),centroid_z_global_um=float(xyz_nm[2]/1000),
            cached_assigned_voxels=int(voxel_count),cached_assigned_volume_um3=float(voxel_count*.08388608),
            color=COLORS.get(rank,TAIL))
        records.append(record);lut[ids]=rank;segment_midpoints[rank]=mid;segment_weights[rank]=w
    total_vox=sum(r['cached_assigned_voxels'] for r in records)
    assert total_vox==27974379
    top_mid=np.concatenate([segment_midpoints[i] for i in [1,2,3]])
    top_w=np.concatenate([segment_weights[i] for i in [1,2,3]])
    main_y=weighted_quantiles(top_mid[:,1],top_w)*1000+OFFSET[1]
    tail_mid=np.concatenate([segment_midpoints[i] for i in range(4,49)])
    tail_w=np.concatenate([segment_weights[i] for i in range(4,49)])
    tail_centers=np.array([r['centroid_global_xyz_nm'] for r in records[3:]])
    summary=dict(upper_branches=len(selected),connected_components=len(records),skeleton_nodes=len(sg),skeleton_edges=len(subset_edges),
        primary_score='sum(branch length * branch median radius)',total_score_um2=total_score,
        top_three_branch_count=sum(r['branches'] for r in records[:3]),top_three_score_fraction=sum(r['score_fraction'] for r in records[:3]),
        top_three_cached_voxel_fraction=sum(r['cached_assigned_voxels'] for r in records[:3])/total_vox,
        top_three_centroid_y_global_um=[r['centroid_y_global_um'] for r in records[:3]],
        top_three_score_weighted_y_p05_p50_p95_global_um=(main_y/1000).tolist(),
        top_three_complete_y_bounds_global_um=[min(r['bounds_global_xyz_nm'][0][1] for r in records[:3])/1000,max(r['bounds_global_xyz_nm'][1][1] for r in records[:3])/1000],
        remaining_component_count=len(records)-3,
        remaining_centroid_z_range_global_um=[float(tail_centers[:,2].min()/1000),float(tail_centers[:,2].max()/1000)],
        remaining_centroid_y_range_global_um=[float(tail_centers[:,1].min()/1000),float(tail_centers[:,1].max()/1000)],
        remaining_centroids_outside_main_y_p05_p95=int(np.sum((tail_centers[:,1]<main_y[0])|(tail_centers[:,1]>main_y[2]))),
        remaining_score_weighted_y_quantiles_global_um=(weighted_quantiles(tail_mid[:,1],tail_w)+OFFSET[1]/1000).tolist(),
        score_vs_cached_voxel_count_spearman=float(spearmanr([r['score_length_times_radius_um2'] for r in records],[r['cached_assigned_voxels'] for r in records]).statistic),
        cached_count_note='Cached branch ownership summed over each skeleton CC. These are not independently computed voxel connected components.',
        rank3_to_rank4_score_ratio=records[2]['score_length_times_radius_um2']/records[3]['score_length_times_radius_um2'],
        no_volume_read=True,labels_changed=0,components_are_not_automatically_dust=True)
    write_json(OUT/'components.json',records);write_json(OUT/'summary.json',summary)
    table(OUT/'components.csv',[{**{k:v for k,v in r.items() if not isinstance(v,(list,dict))},
        'centroid_x_nm':r['centroid_global_xyz_nm'][0],'centroid_y_nm':r['centroid_global_xyz_nm'][1],
        'centroid_z_nm':r['centroid_global_xyz_nm'][2],'branch_ids':';'.join(map(str,r['branch_ids']))} for r in records])
    table(OUT/'branch_components.csv',[dict(branch_id=b['id'],component_id=int(lut[b['id']]),
        length_um=branch_data[b['id']]['length'],radius_median_um=branch_data[b['id']]['radius'],
        length_times_radius_um2=branch_data[b['id']]['score']) for b in selected])
    all_nodes,inverse=np.unique(subset_edges,return_inverse=True)
    rank_for_ci={ci:rank for rank,ci in enumerate(order,1)}
    node_cc=np.array([rank_for_ci[node_component[int(n)]] for n in all_nodes],np.uint32)
    save_arrays(OUT/'upper_components.npz',vertices=graph['vertices'][all_nodes],radius=graph['radius'][all_nodes],
        edges=inverse.reshape(-1,2),component_id=node_cc,cleaned_node_id=all_nodes)
    counts=export_skeletons(OUT/'precomputed_skeletons',graph,branches,lut,OFFSET,'upper_component')
    assert sum(c['edges'] for c in counts.values())==len(subset_edges)
    write_json(OUT/'component_legend.json',dict(attribute='upper_component',offset_xyz_nm=OFFSET,
        interpretation='Only original class-2 branches; component IDs are descending ranks by sum(length * branch median radius), not anatomical classes.',
        components=[dict(id=r['component_id'],name=f"CC {r['component_id']}: {r['branches']} branches, score {r['score_length_times_radius_um2']:.1f} um^2",color=r['color']) for r in records]))
    plots(records,branches,vertices,lut,summary)
    assert digest_file(FIT/'graph/graph.npz')==graph_hash
    assert digest_file(FIT/'classification_fit.npz')==fit_result['frozen_sha256']
    write_json(OUT/'validation.json',dict(skeleton_and_branch_cc_definitions_agree=True,all_133_upper_branches_covered_once=True,
        other_class_edges_excluded=True,shared_junction_endpoints_included=True,cached_voxel_count_total_checked=total_vox,
        graph_and_fit_hashes_unchanged=True,skeleton_component_exports=counts))
    write_json(OUT/'status.json',dict(status='complete',seconds=time.perf_counter()-start))
    finish_report()
    print(json.dumps(summary),flush=True)


def plots(records,branches,vertices,lut,summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    points=vertices+OFFSET[::-1]/1000
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    def save(fig,name):
        for ext in ['png','pdf']:fig.savefig(OUT/f'{name}.{ext}',dpi=180,bbox_inches='tight')
        plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(18,6))
    projections=[(0,1,'Global Z (um)','Global Y (um)','Y–Z: layer and scattered components'),
        (2,1,'Global X (um)','Global Y (um)','X–Y: position in the upper layer'),
        (2,0,'Global X (um)','Global Z (um)','X–Z: spread along the layer')]
    for ax,(horizontal,vertical,xlabel,ylabel,title) in zip(axs,projections):
        for row in records[::-1]:
            polylines=[points[np.asarray(branches[b-1]['nodes'])][:,[horizontal,vertical]] for b in row['branch_ids']]
            ax.add_collection(LineCollection(polylines,colors=row['color'],linewidths=1.7 if row['component_id']<=3 else 1.0,alpha=.95 if row['component_id']<=3 else .7))
        ax.autoscale();ax.invert_yaxis();ax.set_aspect('equal');ax.set(xlabel=xlabel,ylabel=ylabel,title=title)
    handles=[Line2D([0],[0],color=COLORS[i],lw=3,label=f'CC {i}') for i in [1,2,3]]+[Line2D([0],[0],color=TAIL,lw=2,label='CCs 4–48')]
    fig.legend(handles=handles,loc='lower center',ncol=4)
    fig.suptitle('Upper-thick-transverse class only: strict skeleton connected components\nComponent rank uses Σ(branch length × branch median radius); shared junctions connect branches')
    fig.tight_layout(rect=[0,.08,1,.9]);save(fig,'upper_components_spatial')
    fig,axs=plt.subplots(1,3,figsize=(17,5))
    ranks=np.array([r['component_id'] for r in records]);score=np.array([r['score_length_times_radius_um2'] for r in records]);colors=[r['color'] for r in records]
    axs[0].bar(ranks,score,color=colors);axs[0].set(yscale='log',xlabel='Connected component, ranked by Σ L r',ylabel='Σ L r (um²)',title='Component size proxy')
    y=np.array([r['centroid_y_global_um'] for r in records]);z=np.array([r['centroid_z_global_um'] for r in records])
    lo,_,hi=summary['top_three_score_weighted_y_p05_p50_p95_global_um']
    axs[1].axhspan(lo,hi,color='#f5e3c3',alpha=.6,label='Central 90% Y band of CCs 1–3')
    axs[1].scatter(z,y,s=15+400*score/score.max(),color=colors,alpha=.85,edgecolor='white',lw=.5)
    for i in range(3):axs[1].annotate(str(i+1),(z[i],y[i]),xytext=(6,5),textcoords='offset points',weight='bold')
    axs[1].invert_yaxis();axs[1].set(xlabel='CC centroid: global Z (um)',ylabel='CC centroid: global Y (um)',title='Location and relative component size');axs[1].legend(fontsize=8,loc='lower right')
    voxels=np.array([r['cached_assigned_voxels'] for r in records]);axs[2].scatter(score,voxels,color=colors,s=30,alpha=.9)
    axs[2].set(xscale='log',yscale='log',xlabel='Skeleton score Σ L r (um²)',ylabel='Cached assigned voxel count',title=f"Size-proxy check: Spearman ρ={summary['score_vs_cached_voxel_count_spearman']:.3f}")
    fig.suptitle('48 upper-class components; labels remain unchanged\nVoxel counts are reused from saved branch statistics; no volume was loaded')
    fig.tight_layout(rect=[0,0,1,.88]);save(fig,'upper_components_sizes')


def finish_report():
    """Read back every exported CC and record the interpretation for review."""
    from cloudvolume import Skeleton
    import markdown
    import shutil

    records=json.loads((OUT/'components.json').read_text())
    summary=json.loads((OUT/'summary.json').read_text())
    compact=load_arrays(OUT/'upper_components.npz')
    attrs=json.loads((OUT/'precomputed_skeletons/info').read_text())['vertex_attributes']
    edges=compact['edges'];labels=compact['component_id']
    assert np.array_equal(labels[edges[:,0]],labels[edges[:,1]])
    seen=[]
    for row in records:
        cc=row['component_id'];nodes=np.flatnonzero(labels==cc)
        edge_mask=labels[edges[:,0]]==cc
        expected_edges=edges[edge_mask]
        sk=Skeleton.from_precomputed((OUT/'precomputed_skeletons'/str(cc)).read_bytes(),
            segid=cc,vertex_attributes=attrs)
        assert np.array_equal(sk.vertices,(compact['vertices'][nodes,::-1]+OFFSET).astype(np.float32))
        assert np.array_equal(sk.radii,compact['radius'][nodes].astype(np.float32))
        assert np.all(sk.upper_component==cc)
        assert np.array_equal(nodes[sk.edges],expected_edges)
        cg=nx.Graph();cg.add_nodes_from(range(len(nodes)));cg.add_edges_from(sk.edges.tolist())
        assert nx.is_connected(cg)
        assert len(nodes)==row['nodes'] and len(sk.edges)==row['edges']
        seen.extend(map(tuple,np.sort(expected_edges,axis=1)))
    assert len(set(seen))==len(edges)==16704
    validation=json.loads((OUT/'validation.json').read_text())
    validation.update(all_48_exports_read_back=True,exact_export_geometry_radii_attributes=True,
        unique_edge_coverage=True,each_export_connected=True)
    write_json(OUT/'validation.json',validation)

    groups=[]
    for name,rows in [('ranks_1_to_3',records[:3]),('ranks_4_to_10',records[3:10]),('ranks_11_to_48',records[10:])]:
        groups.append(dict(name=name,components=len(rows),branches=sum(r['branches'] for r in rows),
            score_fraction=sum(r['score_fraction'] for r in rows),
            cached_voxel_fraction=sum(r['cached_assigned_voxels'] for r in rows)/27974379,
            centroid_y_range_global_um=[min(r['centroid_y_global_um'] for r in rows),max(r['centroid_y_global_um'] for r in rows)],
            centroid_z_range_global_um=[min(r['centroid_z_global_um'] for r in rows),max(r['centroid_z_global_um'] for r in rows)]))
    summary['descriptive_rank_groups']=groups
    summary['rank_group_note']='Descriptive summaries only; no dust or keep cutoff has been selected.'
    summary['top_ten_score_fraction']=sum(r['score_fraction'] for r in records[:10])
    summary['top_ten_cached_voxel_fraction']=sum(r['cached_assigned_voxels'] for r in records[:10])/27974379
    write_json(OUT/'summary.json',summary)
    runtime=json.loads((OUT/'status.json').read_text())['seconds']
    rows='\n'.join(f"| {r['component_id']} | {r['branches']} | {r['score_length_times_radius_um2']:,.1f} | {100*r['score_fraction']:.2f}% | {r['centroid_y_global_um']:.1f} | {r['centroid_z_global_um']:.1f} |" for r in records[:10])
    report=f'''# Upper-thick-transverse skeleton components — November 8, 2026

The **133 upper-thick-transverse branches form 48 connected components**. The largest components concentrate in an upper Y layer, consistent with Tim's observation. The many small fragments are scattered across Z and extend farther in Y. This inspection is restricted to the upper category on the accepted stud-cleaned skeleton and frozen k=2 hierarchy.

## Definition and ranking

A component consists only of class-2 branch paths connected through shared junction endpoints. A path through any other category does not connect two components. Junctions with saved branch owner zero are included as endpoints. The result is independently identical whether computed on actual skeleton edges or the induced branch-connectivity graph.

The requested ranking is **S = Σ(branch length × branch median radius)**. Length is the existing branch arc length; radius is its existing all-node median EDT radius. S has units µm² and is a size proxy, not a physical volume estimate. No radius or branch measurement was recomputed. Position summaries weight centerline segments by segment length × that branch's median radius.

## Spatial finding

The three largest components contain **66 branches and 66.89% of S**. Their weighted Y centers are **335.2, 330.3, and 379.1 µm** in global coordinates. Their combined central 90% of S lies at **Y = 310.5–392.7 µm**; their complete Y extent is 276.7–411.4 µm. The third-largest component has 2.48 times the score of the fourth.

The largest ten contain **90 branches and 90.73% of S**, with Y centers between **275.0 and 385.8 µm**. The remaining 38 contain only **9.27% of S**, with centers spanning **Z = 443.5–1079.9 µm** and **Y = 319.1–638.4 µm**. These rank groups describe the distribution; they are not a fitted keep/discard threshold.

Large components also extend across Z. The useful distinction is component size together with concentration around the Y layer, rather than Z spread alone. Some smaller components occupy the same layer and look like vessel fragments; this analysis does not establish that all small components are dust. In particular, CC 10 is a single 106.7-µm branch with an 11.1-µm median radius.

![Actual skeleton projections; top three components colored, others gray](upper_components_spatial.png)

| CC rank | Branches | Σ Lr (µm²) | Share of S | Center Y (µm) | Center Z (µm) |
|---|---:|---:|---:|---:|---:|
{rows}

All coordinates above are global physical coordinates. Multiply µm by 1000 for viewer coordinates in nm. [Full component table](components.csv) includes global XYZ centers and branch IDs; [components.json](components.json) also contains complete bounds and weighted position quantiles.

## Check against already saved branch territories

Without loading a volume, existing branch-assignment voxel counts can be summed for the branches of each skeleton CC. The top three account for **71.75%** of the upper-category assigned voxels; the top ten account for **93.38%**. Across all 48 CCs, the requested S ranking has **Spearman correlation 0.894** with these counts. This supports its use as a coarse size score. These territories inherit the existing branch-volume assignment; they are not independently measured voxel connected components or anatomical ground truth.

![Component sizes, Y–Z centers, and comparison with cached voxel counts](upper_components_sizes.png)

## Saved artifacts and validation

- [precomputed_skeletons/](precomputed_skeletons/) contains 48 skeleton segments, one per CC, registered in global XYZ nm. IDs 1–48 are descending S ranks, not anatomical classes. The per-node attribute is `upper_component`; the [legend](component_legend.json) records names and colors.
- [upper_components.npz](upper_components.npz) contains the upper-only subgraph, local ZYX-nm positions, radii, node component IDs, and source cleaned-node IDs. [branch_components.csv](branch_components.csv) maps all 133 branches to CCs.
- [summary.json](summary.json), [plan.json](plan.json), and [validation.json](validation.json) record statistics, provenance, and checks. Both figures also have PDF copies.

All 48 skeletons were read back and checked for exact geometry, radii, component attributes, connectivity, and unique coverage of all **16,704 upper-category edges**. All 133 branches occur exactly once. Source graph and frozen fit hashes remain unchanged. Analysis, initial validation and plot/export took **{runtime:.2f} seconds**; final report/readback adds a short separate pass.

No labels were changed, no junctions were merged, and no depth propagation or dense segmentation was run. The capillary split is fixed. The earlier proposal to inspect both upper and lower categories is superseded by the user's upper-only clarification.

Implementation: `scripts/inspect_upper_transverse_components.py`. A local source snapshot and artifact hashes accompany this report. The graph and classification inputs are in `../cleaned_classification_k2_k3_2026-11-07/`; cached branch counts are in `../cleaned_classification_volume_2026-11-08/branch_run/segmentation.json`.
'''
    (OUT/'README.md').write_text(report)
    rendered=markdown.markdown(report,extensions=['tables','fenced_code'])
    (OUT/'README.html').write_text('<!doctype html><meta charset="utf-8"><title>Upper vessel connected components</title>'
        '<style>body{font:16px/1.6 system-ui;max-width:1100px;margin:35px auto;padding:0 24px;color:#263238}'
        'img{max-width:100%}table{border-collapse:collapse}td,th{padding:5px 14px;border:1px solid #ddd}'
        'code{background:#f3f4f5}</style>'+rendered)
    source=OUT/'source_snapshot';source.mkdir(exist_ok=True)
    repo=Path(__file__).resolve().parents[1]
    for rel in ['scripts/inspect_upper_transverse_components.py','src/VesselEMPy/attributes.py','src/VesselEMPy/io.py']:
        target=source/rel;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/rel,target)
    write_json(OUT/'artifact_sha256.json',{str(p.relative_to(OUT)):digest_file(p) for p in sorted(OUT.rglob('*'))
        if p.is_file() and p.name!='artifact_sha256.json'})


if __name__=='__main__':main()
