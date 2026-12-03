"""Describe lower-CC node-radius/position correlations without changing labels."""
from VesselEMPy.research_paths import research_path
import csv
import json
from pathlib import Path
import shutil
import time

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import pearsonr, spearmanr

from VesselEMPy.io import digest_file, load_arrays, write_json

ROOT=research_path('analysis')
OUT=ROOT/'lower_radius_position_2026-11-08'


def weighted_pearson(x,y,w):
    w=np.asarray(w,dtype=float);w=w/w.sum()
    x=np.asarray(x)-np.sum(w*x);y=np.asarray(y)-np.sum(w*y)
    return float(np.sum(w*x*y)/np.sqrt(np.sum(w*x*x)*np.sum(w*y*y)))


def correlations(rows):
    answer={}
    for method,rkey,prefix in [('ordinary_unique_node_mean','node_radius_mean_um','node_mean'),
                               ('arc_weighted_node_mean','node_radius_arc_mean_um','centerline_centroid')]:
        y=np.array([r[rkey] for r in rows]);w=np.array([r['length_um'] for r in rows])
        answer[method]={}
        for axis in 'xyz':
            x=np.array([r[f'{prefix}_{axis}_um'] for r in rows])
            answer[method][axis]=dict(pearson_r=float(pearsonr(x,y).statistic),
                spearman_rho=float(spearmanr(x,y).statistic),
                length_weighted_pearson_r=weighted_pearson(x,y,w))
    return answer


def main():
    started=time.perf_counter();OUT.mkdir(exist_ok=False)
    source=ROOT/'cleaned_classification_volume_2026-11-08/branch_run'
    paths=dict(graph=source/'graph.npz',branches=source/'branches.json',
        components=ROOT/'lower_transverse_components_2026-11-08/components.json',
        radius_audit=ROOT/'component_radius_orientation_2026-11-08/component_radii.json',
        accepted_classes=ROOT/'upper_context_volumes_2026-11-08/upper10/branch_classes.csv')
    hashes={str(p):digest_file(p) for p in paths.values()}
    write_json(OUT/'plan.json',dict(scope='All 54 unchanged lower-category skeleton CCs; descriptive radius-position association.',
        primary='One point/equal vote per CC; arithmetic unique-node and arc-length-weighted node summaries.',
        position='Centroids use equal-node or physical-length weights, never radius weights.',
        sensitivity='Largest ten by existing Lr score; ten longest; omission of CC3; leave-one-out Y correlation.',
        input_sha256=hashes,labels_changed=False,dense_volume_read=False))
    graph=load_arrays(paths['graph']);branches=json.loads(paths['branches'].read_text())
    components=json.loads(paths['components'].read_text())
    cached={r['cc_rank']:r for r in json.loads(paths['radius_audit'].read_text()) if r['category']=='lower'}
    with paths['accepted_classes'].open() as f:classes={int(r['branch_id']):int(r['class_id']) for r in csv.DictReader(f)}
    xyz=graph['vertices'][:,::-1]/1000+[282.112,245.760,316.160]
    radius=graph['radius']/1000
    records=[];length_errors=[];radius_errors=[]
    for c in components:
        assert all(classes[b]==3 for b in c['branch_ids'])
        pieces=[]
        for b in c['branch_ids']:
            nodes=np.asarray(branches[b-1]['nodes'],dtype=np.int64)
            pieces.append(np.column_stack([nodes[:-1],nodes[1:]]))
        edges=np.concatenate(pieces)
        assert len(np.unique(np.sort(edges,axis=1),axis=0))==len(edges)
        nodes,inverse=np.unique(edges,return_inverse=True)
        assert len(nodes)==c['nodes']
        length=np.linalg.norm(xyz[edges[:,1]]-xyz[edges[:,0]],axis=1)
        weights=np.bincount(inverse,weights=np.repeat(length/2,2),minlength=len(nodes))
        assert np.isclose(weights.sum(),c['total_length_um'])
        mean=float(radius[nodes].mean());arc_mean=float(np.average(radius[nodes],weights=weights))
        assert np.isclose(arc_mean,cached[c['component_id']]['node_radius_arc_weighted_mean_um'])
        center=xyz[nodes].mean(axis=0);arc_center=np.average(xyz[nodes],axis=0,weights=weights)
        r=dict(component_id=c['component_id'],nodes=len(nodes),branches=len(c['branch_ids']),
            length_um=float(weights.sum()),size_score_Lr_um2=c['score_length_times_radius_um2'],
            node_radius_mean_um=mean,node_radius_arc_mean_um=arc_mean,
            node_radius_arc_p10_um=cached[c['component_id']]['node_radius_arc_weighted_p10_um'],
            node_radius_arc_p90_um=cached[c['component_id']]['node_radius_arc_weighted_p90_um'],
            previous_radius_weighted_y_um=c['centroid_y_global_um'])
        r.update({f'node_mean_{axis}_um':float(v) for axis,v in zip('xyz',center)})
        r.update({f'centerline_centroid_{axis}_um':float(v) for axis,v in zip('xyz',arc_center)})
        records.append(r)
        length_errors.append(abs(weights.sum()-c['total_length_um']))
        radius_errors.append(abs(arc_mean-cached[c['component_id']]['node_radius_arc_weighted_mean_um']))
    assert len(records)==54
    sets=dict(all54=records,largest10_by_existing_Lr_score=records[:10],
        longest10=sorted(records,key=lambda r:r['length_um'],reverse=True)[:10],
        excluding_CC3=[r for r in records if r['component_id']!=3])
    stats={name:dict(n=len(rows),component_ids=[r['component_id'] for r in rows],
        correlations=correlations(rows)) for name,rows in sets.items()}
    loo=[]
    for excluded in records:
        subset=[r for r in records if r['component_id']!=excluded['component_id']]
        c=correlations(subset)['arc_weighted_node_mean']['y']
        loo.append(dict(excluded_component_id=excluded['component_id'],**c))
    summary=dict(groups=stats,leave_one_out_y=loo,
        interpretation='Descriptive within-volume CC correlations; no independent biological replicates or classification accuracy estimate. Largest-Lr subset selection itself includes radius.',
        primary_position_has_no_radius_weight=True,labels_changed=False,dense_volume_read=False)
    write_json(OUT/'summary.json',summary);write_json(OUT/'components.json',records)
    with (OUT/'components.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    plots(records,stats)
    report(records,stats)
    assert hashes=={str(p):digest_file(p) for p in paths.values()}
    write_json(OUT/'validation.json',dict(all_source_hashes_unchanged=True,all_lower_members_preserved=True,
        all_selected_edges_unique=True,unique_node_counts_match_saved_ccs=True,
        max_arc_length_difference_um=float(max(length_errors)),
        max_cached_arc_radius_difference_um=float(max(radius_errors)),cached_radii_only=True,
        labels_changed=False,dense_volume_read=False))
    write_json(OUT/'status.json',dict(status='complete',seconds=time.perf_counter()-started))
    shutil.copy2(__file__,OUT/Path(__file__).name)
    write_json(OUT/'artifact_sha256.json',{p.name:digest_file(p) for p in OUT.iterdir() if p.is_file() and p.name!='artifact_sha256.json'})
    print(json.dumps(stats,indent=2),flush=True)


def plots(rows,stats):
    colors={1:'#6552a5',2:'#d87918',3:'#287eb8',4:'#219d91',5:'#c34c60'}
    fig,axes=plt.subplots(1,3,figsize=(14.5,4.8),layout='constrained')
    size=np.array([r['length_um'] for r in rows]);size=20+220*np.sqrt(size/size.max())
    for axis,ax in zip('xyz',axes):
        for r,s in zip(rows,size):
            x=r[f'centerline_centroid_{axis}_um'];y=r['node_radius_arc_mean_um']
            color=colors.get(r['component_id'],'#9ba9ae')
            ax.scatter(x,y,s=s,c=color,alpha=.85,edgecolor='white',linewidth=.5,zorder=3)
            if r['component_id']<=5:
                ax.annotate(str(r['component_id']),(x,y),xytext=(5,6),textcoords='offset points',fontsize=10,color=color,fontweight='bold')
        c=stats['all54']['correlations']['arc_weighted_node_mean'][axis]
        ax.set_xlabel(f'CC centerline centroid: global {axis.upper()} (µm)')
        ax.set_title(f"Pearson r = {c['pearson_r']:.2f}; Spearman ρ = {c['spearman_rho']:.2f}")
        ax.grid(alpha=.15);ax.spines[['top','right']].set_visible(False)
    axes[0].set_ylabel('Mean node radius, arc-length weighted (µm)')
    fig.suptitle('54 lower-category components: radius versus position\nEach CC has equal statistical weight; marker size represents centerline length; labels identify CCs 1–5')
    fig.savefig(OUT/'radius_position_all_axes.png',dpi=180)
    fig.savefig(OUT/'radius_position_all_axes.pdf');plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(10.5,4.7),layout='constrained',sharey=True)
    for ax,group,title in zip(axes,['all54','largest10_by_existing_Lr_score'],['All 54 lower CCs','Largest 10 by the existing ΣLr score']):
        ids=set(stats[group]['component_ids'])
        selected=[r for r in rows if r['component_id'] in ids]
        for r in selected:
            x=r['centerline_centroid_y_um'];y=r['node_radius_arc_mean_um']
            ax.scatter(x,y,s=65,color=colors.get(r['component_id'],'#9ba9ae'),zorder=3)
            if r['component_id']<=5:ax.annotate(str(r['component_id']),(x,y),xytext=(5,6),textcoords='offset points',fontsize=10)
        c=stats[group]['correlations']['arc_weighted_node_mean']['y']
        ax.set_title(f"{title}\nr = {c['pearson_r']:.2f}, ρ = {c['spearman_rho']:.2f}")
        ax.set_xlabel('Global Y centroid (µm); larger Y is toward bottom')
        ax.grid(alpha=.15);ax.spines[['top','right']].set_visible(False)
    axes[0].set_ylabel('Mean node radius, arc-length weighted (µm)')
    fig.suptitle('A size-selected subset can show a trend absent across all components')
    fig.savefig(OUT/'radius_y_size_sensitivity.png',dpi=180)
    fig.savefig(OUT/'radius_y_size_sensitivity.pdf');plt.close(fig)


def report(rows,stats):
    lines=[]
    for method,label in [('ordinary_unique_node_mean','Ordinary unique-node mean'),('arc_weighted_node_mean','Arc-length-weighted node mean')]:
        for axis,c in stats['all54']['correlations'][method].items():
            lines.append(f"| {label} | {axis.upper()} | {c['pearson_r']:.3f} | {c['spearman_rho']:.3f} |")
    sensitivity=[]
    for group,label in [('all54','All 54 CCs'),('largest10_by_existing_Lr_score','Largest 10 by ΣLr'),('longest10','10 longest CCs'),('excluding_CC3','All except CC 3')]:
        c=stats[group]['correlations']['arc_weighted_node_mean']['y']
        sensitivity.append(f"| {label} | {stats[group]['n']} | {c['pearson_r']:.3f} | {c['spearman_rho']:.3f} |")
    examples='\n'.join(f"| {r['component_id']} | {r['centerline_centroid_y_um']:.1f} | {r['node_radius_mean_um']:.2f} | {r['node_radius_arc_mean_um']:.2f} |" for r in rows[:5])
    c=stats['all54']['correlations']['arc_weighted_node_mean']['y']
    text=f'''# Lower-component node radius versus position — November 8, 2026

The question is whether the average radius of nodes in a component correlates
with its position. The primary population is **all 54 lower-category CCs**, which
remain unchanged in the visually accepted upper10 classification.

## Measurements

Two summaries are reported. The ordinary mean counts each unique skeleton node
once, including shared junctions once within its CC, and uses the corresponding
ordinary XYZ centroid. The physical-length summary gives each selected edge half
its arc length at each endpoint, then uses those weights for both radius and XYZ
centroid. Its total weight equals the component's centerline length. This reduces
bias from uneven node spacing. Both reuse existing node EDT radii; no radius or
dense-mask computation was rerun.

Centroids here contain **no radius weighting**. Earlier CC reports used length ×
branch radius for their position summaries, so individual centroid values can
differ slightly. Keeping position independent of radius avoids building radius
into both sides of the comparison.

Each CC contributes one equally weighted point to the primary correlations.
Pearson r describes linear association; Spearman rho describes rank association.
Values near zero indicate little linear/monotonic trend, not absence of every
possible spatial pattern. These are descriptive measurements of selected
components from one network, without claims of independent biological replication.

## All components

| Radius/position summary | Axis | Pearson r | Spearman rho |
|---|---|---:|---:|
{chr(10).join(lines)}

For the main upper-to-lower coordinate, **Y**, the arc-weighted summary gives
**r = {c['pearson_r']:.3f}, rho = {c['spearman_rho']:.3f}**. Across all components,
there is no strong overall tendency for mean radius to increase toward the bottom.
Larger global Y is toward the bottom in the current visualization.

![XYZ comparisons](radius_position_all_axes.png)

## Sensitivity to component size and the thickest main bottom component

| Subset | CCs | Y Pearson r | Y Spearman rho |
|---|---:|---:|---:|
{chr(10).join(sensitivity)}

The largest-component subset shows a clearer positive association. The existing
ΣLr ranking itself includes radius, so that subset is a descriptive sensitivity
check rather than independent confirmation. The ten-longest subset is included
as a control using length alone. Omitting CC 3 shows the influence of the very
thick bottom component; all leave-one-out Y correlations are saved in summary.json.

Giving components weight proportional to their total centerline length produces
a Y weighted Pearson correlation of **{c['length_weighted_pearson_r']:.3f}**. This
answers a different question emphasizing longer structures; it is not the
equal-component statistic above. Small components are retained in the main
analysis rather than silently removed as dust.

![Component-size sensitivity](radius_y_size_sensitivity.png)

## Concrete components

| Lower CC | Arc-length centroid Y (µm) | Ordinary mean node radius (µm) | Arc-weighted mean node radius (µm) |
|---|---:|---:|---:|
{examples}

Bottom CC 3 is particularly thick, and bottom CC 1 is thicker on average than the
inspected middle components. Bottom CC 4 remains thinner than middle CC 2. Thus
position and thickness can provide complementary evidence, but these data do not
support treating either as a reliable substitute for the other or a complete
bottom-versus-middle classification rule.

## Artifacts and validation

- components.csv/json: unique-node means, arc-weighted means, both XYZ centroids,
  sizes, component IDs and the previous Y summary for comparison.
- summary.json: both correlation definitions for each axis, size controls,
  component-length-weighted correlations and leave-one-out checks.
- plan.json and validation.json: source hashes, selected population and checks.

Unique node counts and summed edge lengths match the saved CCs. Arc-weighted node
radius means reproduce the earlier radius audit. Accepted lower labels and all
source hashes remain unchanged. No label, skeleton, graph edge or volume changed.
'''
    (OUT/'README.md').write_text(text)
    import markdown
    (OUT/'README.html').write_text('<!doctype html><meta charset="utf-8"><style>'
        'body{font:16px/1.6 system-ui;max-width:1100px;margin:35px auto;padding:0 24px}'
        'img{max-width:100%}table{border-collapse:collapse}td,th{border:1px solid #ddd;padding:6px 10px}</style>'
        +markdown.markdown(text,extensions=['tables','fenced_code']))


if __name__=='__main__':main()
