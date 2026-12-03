#!/usr/bin/env python3
"""Inspect lower-category CCs and their existing connections; no relabeling."""
from VesselEMPy.research_paths import research_path
from collections import Counter
import json
from pathlib import Path
import shutil
import time

import networkx as nx
import numpy as np
from scipy.stats import spearmanr

from VesselEMPy.attributes import export_skeletons
from VesselEMPy.io import digest_file, load_arrays, save_arrays
from VesselEMPy.analysis_io import write_json
from VesselEMPy.analysis_io import table
from inspect_upper_transverse_components import weighted_quantiles

PAPER = research_path('paper')
FIT = PAPER / 'analysis/cleaned_classification_k2_k3_2026-11-07'
COUNTS = PAPER / 'analysis/cleaned_classification_volume_2026-11-08/branch_run'
UPPER = PAPER / 'analysis/upper_transverse_components_2026-11-08'
OUT = PAPER / 'analysis/lower_transverse_components_2026-11-08'
OFFSET = np.array([282112., 245760., 316160.])
COLORS = {1: '#6552a5', 2: '#d87918', 3: '#287eb8', 4: '#219d91', 5: '#c34c60'}
TAIL = '#8b979e'


def main():
    started = time.perf_counter()
    if OUT.exists():
        raise FileExistsError('Preserve previous analysis; select a fresh output path.')
    OUT.mkdir(parents=True)
    fit_info = json.loads((FIT / 'fit_results.json').read_text())
    hashes = {str(FIT / 'classification_fit.npz'): fit_info['frozen_sha256'],
              **{p: h for p, h in fit_info['input_sha256'].items() if '/graph/' in p}}
    marker = json.loads((COUNTS / 'segment.stage.json').read_text())
    hashes[str(COUNTS / 'segmentation.json')] = marker['artifacts']['segmentation.json']
    hashes[str(UPPER / 'components.json')] = digest_file(UPPER / 'components.json')
    for path, sha in hashes.items():
        assert digest_file(path) == sha
    assert json.loads((COUNTS / 'graph.stage.json').read_text())['artifacts']['graph.npz'] == hashes[str(FIT / 'graph/graph.npz')]
    write_json(OUT / 'plan.json', dict(category=3, primary_score='sum(branch length * branch median radius), um^2',
        connectivity='Class-3 branch paths sharing junction endpoints; other classes never bridge a CC.',
        connections='Separate read-only diagnostic: fewest branch-adjacency steps through existing noncapillary labels; no paths added or labels changed.',
        scope='Lower category inspection. Reuse upper CCs as context. No dense mask reads, anatomical label use, radius remeasurement, pruning, merging, classification or segmentation.',
        input_sha256=hashes))
    graph = load_arrays(FIT / 'graph/graph.npz')
    points = graph['vertices'] / 1000 + OFFSET[::-1] / 1000
    branches = json.loads((FIT / 'graph/branches.json').read_text())
    metrics = json.loads((FIT / 'graph/metrics.json').read_text())
    counts = json.loads((COUNTS / 'segmentation.json').read_text())['voxel_counts']
    with np.load(FIT / 'classification_fit.npz') as f:
        labels = f['hierarchy_k2']; initial = f['initial_k2']; align = f['y_alignment']
        radius = f['radius_median_um']; position = f['position_zyx_um']
    secondary = fit_info['variants']['2']['secondary']
    y_boundary = float(np.mean(secondary['transverse_depth_centers_um']) + OFFSET[1] / 1000)
    predicted_lower = ((initial == 2) & (align < secondary['direction_alignment_threshold']) &
        (radius >= secondary['transverse_size_threshold_um']) & (position[:, 1] + OFFSET[1] / 1000 >= y_boundary))
    assert np.array_equal(predicted_lower, labels == 3)
    selected = [b for b in branches if labels[b['id'] - 1] == 3]
    edges = np.concatenate([np.column_stack([b['nodes'][:-1], b['nodes'][1:]]) for b in selected])
    skeleton = nx.Graph(); skeleton.add_edges_from(edges.tolist())
    components = list(nx.connected_components(skeleton))
    node_cc = {n: c for c, nodes in enumerate(components) for n in nodes}
    memberships = [[] for _ in components]
    data = {}
    for b in selected:
        p = points[b['nodes']]; ds = np.linalg.norm(np.diff(p, axis=0), axis=1)
        r = b['median_radius_nm'] / 1000; length = b['length_nm'] / 1000
        assert np.isclose(ds.sum(), length)
        memberships[node_cc[b['nodes'][0]]].append(b['id'])
        assert len({node_cc[n] for n in b['nodes']}) == 1
        data[b['id']] = dict(length=length, radius=r, score=length*r,
            mid=(p[:-1]+p[1:])/2, weight=ds*r)
    bg = nx.Graph(); bg.add_nodes_from(range(1, len(branches)+1)); bg.add_edges_from(metrics['connectivity_edges'])
    assert {frozenset(c) for c in nx.connected_components(bg.subgraph([b['id'] for b in selected]))} == {frozenset(c) for c in memberships}
    order = sorted(range(len(components)), key=lambda c: (-sum(data[i]['score'] for i in memberships[c]), min(memberships[c])))
    upper = json.loads((UPPER / 'components.json').read_text())
    noncap = bg.subgraph(np.flatnonzero(labels != 1)+1)
    # These paths are a diagnostic only. They do not alter strict component membership.
    lower_distance, lower_paths = nx.multi_source_dijkstra(noncap, sorted(memberships[order[0]]), weight=None)
    upper_seeds = sorted(i for row in upper[:3] for i in row['branch_ids'])
    upper_distance, upper_paths = nx.multi_source_dijkstra(noncap, upper_seeds, weight=None)
    def route(ids, distance, paths):
        reachable = set(ids).intersection(distance)
        if not reachable:
            return dict(reachable_without_capillaries=False, intervening_branches=None, branch_ids=[])
        best = min(reachable, key=lambda i: (distance[i], i)); path = paths[best]
        return dict(reachable_without_capillaries=True, intervening_branches=max(0, len(path)-2), branch_ids=path,
            classes=[int(labels[i-1]) for i in path],
            intervening_total_branch_length_um=sum(branches[i-1]['length_nm']/1000 for i in path[1:-1]))
    total = sum(d['score'] for d in data.values()); records = []; lut = np.zeros(len(branches)+1, np.uint32)
    for rank, ci in enumerate(order, 1):
        ids = sorted(memberships[ci]); nodes = np.array(sorted(components[ci])); p = points[nodes]
        mid = np.concatenate([data[i]['mid'] for i in ids]); w = np.concatenate([data[i]['weight'] for i in ids])
        center = np.average(mid, axis=0, weights=w); q = np.array([weighted_quantiles(mid[:, axis], w) for axis in range(3)])
        anchor = nodes[np.argmin(np.linalg.norm(p-center, axis=1))]
        neighbors = set().union(*(set(bg.neighbors(i)) for i in ids))-set(ids)
        assert not any(labels[i-1] == 3 for i in neighbors)
        score = sum(data[i]['score'] for i in ids); length = sum(data[i]['length'] for i in ids)
        nedges = sum(len(branches[i-1]['nodes'])-1 for i in ids)
        records.append(dict(component_id=rank, branch_ids=ids, branches=len(ids), nodes=len(nodes), edges=nedges,
            cycle_rank=nedges-len(nodes)+1, score_length_times_radius_um2=score, score_fraction=score/total,
            total_length_um=length, length_weighted_radius_um=score/length,
            centroid_global_xyz_nm=(center[::-1]*1000).tolist(),
            centroid_y_global_um=float(center[1]), centroid_z_global_um=float(center[0]),
            bounds_global_xyz_nm=[(p.min(0)[::-1]*1000).tolist(), (p.max(0)[::-1]*1000).tolist()],
            weighted_position_quantiles_global_zyx_um=q.tolist(),
            inspection_node_global_xyz_nm=(points[anchor, ::-1]*1000).tolist(), inspection_cleaned_node_id=int(anchor),
            cached_assigned_voxels=sum(counts[str(i)] for i in ids),
            neighboring_branch_class_counts=Counter(int(labels[i-1]) for i in neighbors),
            neighboring_branch_ids=sorted(neighbors),
            route_to_largest_lower_cc=route(ids, lower_distance, lower_paths),
            route_to_top_three_upper_ccs=route(ids, upper_distance, upper_paths), color=COLORS.get(rank, TAIL)))
        lut[ids] = rank
    total_voxels = sum(r['cached_assigned_voxels'] for r in records)
    assert total_voxels == 10865169
    all_nodes, inverse = np.unique(edges, return_inverse=True)
    cc_rank = {ci: rank for rank, ci in enumerate(order, 1)}
    save_arrays(OUT / 'lower_components.npz', vertices=graph['vertices'][all_nodes], radius=graph['radius'][all_nodes],
        edges=inverse.reshape(-1, 2), cleaned_node_id=all_nodes,
        component_id=np.array([cc_rank[node_cc[n]] for n in all_nodes], np.uint32))
    exported = export_skeletons(OUT / 'precomputed_skeletons', graph, branches, lut, OFFSET, 'lower_component')
    from cloudvolume import Skeleton
    info = json.loads((OUT / 'precomputed_skeletons/info').read_text()); seen = []
    for row in records:
        cc = row['component_id']; path_edges = np.concatenate([np.column_stack([branches[i-1]['nodes'][:-1], branches[i-1]['nodes'][1:]]) for i in row['branch_ids']])
        nodes, local_edges = np.unique(path_edges, return_inverse=True)
        sk = Skeleton.from_precomputed((OUT / 'precomputed_skeletons' / str(cc)).read_bytes(), segid=cc, vertex_attributes=info['vertex_attributes'])
        assert np.array_equal(sk.vertices, (graph['vertices'][nodes, ::-1]+OFFSET).astype(np.float32))
        assert np.array_equal(sk.radii, graph['radius'][nodes].astype(np.float32))
        assert np.array_equal(sk.edges, local_edges.reshape(-1, 2)) and np.all(sk.lower_component == cc)
        assert nx.is_connected(nx.from_edgelist(sk.edges.tolist()))
        seen.extend(map(tuple, np.sort(path_edges, axis=1)))
    assert len(set(seen)) == len(edges)
    write_json(OUT / 'components.json', records)
    table(OUT / 'components.csv', [{**{k: v for k, v in row.items() if not isinstance(v, (list, dict))},
        'branch_ids': ';'.join(map(str, row['branch_ids'])),
        'inspection_xyz_nm': ';'.join(str(round(v)) for v in row['inspection_node_global_xyz_nm']),
        'y_min_um': row['bounds_global_xyz_nm'][0][1]/1000, 'y_max_um': row['bounds_global_xyz_nm'][1][1]/1000} for row in records])
    table(OUT / 'branch_components.csv', [dict(branch_id=b['id'], component_id=int(lut[b['id']]),
        length_um=data[b['id']]['length'], radius_median_um=data[b['id']]['radius']) for b in selected])
    write_json(OUT / 'component_legend.json', dict(attribute='lower_component',
        interpretation='Frozen class 3 only. CC IDs are descending sum(length * branch median radius) ranks, not anatomical classes.',
        components=[dict(id=r['component_id'], name=f"CC {r['component_id']}: {r['branches']} branches", color=r['color']) for r in records]))
    summary = dict(branches=len(selected), connected_components=len(records), total_score_um2=total,
        cached_assigned_voxels=total_voxels,
        top_three_score_fraction=sum(r['score_fraction'] for r in records[:3]),
        top_ten_score_fraction=sum(r['score_fraction'] for r in records[:10]),
        top_ten_cached_voxel_fraction=sum(r['cached_assigned_voxels'] for r in records[:10])/total_voxels,
        top_ten_centroid_y_range_global_um=[min(r['centroid_y_global_um'] for r in records[:10]), max(r['centroid_y_global_um'] for r in records[:10])],
        graph_y_bounds_global_um=[float(points[:, 1].min()), float(points[:, 1].max())],
        existing_upper_lower_boundary_global_y_um=y_boundary,
        existing_radius_threshold_um=secondary['transverse_size_threshold_um'],
        existing_abs_y_alignment_threshold=secondary['direction_alignment_threshold'],
        score_vs_cached_voxels_spearman=float(spearmanr([r['score_length_times_radius_um2'] for r in records], [r['cached_assigned_voxels'] for r in records]).statistic),
        second_cc=records[1], fifth_cc=records[4],
        cc1_cc3_connector=records[2]['route_to_largest_lower_cc'],
        labels_changed=0, no_dense_volume_read=True)
    bridge_ids = records[2]['route_to_largest_lower_cc']['branch_ids'][1:-1]
    summary['cc1_cc3_intervening_details'] = [dict(branch_id=i, class_id=int(labels[i-1]),
        length_um=branches[i-1]['length_nm']/1000, median_radius_um=branches[i-1]['median_radius_nm']/1000,
        abs_y_alignment=float(align[i-1]),
        endpoint_global_xyz_nm=(points[np.array(branches[i-1]['nodes'])[[0, -1]], ::-1]*1000).tolist()) for i in bridge_ids]
    write_json(OUT / 'summary.json', summary)
    plots(records, branches, points, upper, summary)
    for path, sha in hashes.items():
        assert digest_file(path) == sha
    write_json(OUT / 'validation.json', dict(input_hashes_unchanged=True, branch_and_skeleton_ccs_agree=True,
        cached_frozen_rule_exactly_reconstructs_class_3=True, all_selected_branches_covered_once=True,
        all_skeleton_exports_read_back=True, exact_geometry_radii_edges_attributes=True,
        each_export_connected=True, unique_skeleton_edge_coverage=len(edges), exports=exported))
    write_json(OUT / 'status.json', dict(status='complete', seconds=time.perf_counter()-started))
    finish_report()
    print(json.dumps({k: v for k, v in summary.items() if k not in ['second_cc', 'fifth_cc']}), flush=True)


def plots(records, branches, points, upper, summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
    def save(fig, name):
        for ext in ['png', 'pdf']:
            fig.savefig(OUT / f'{name}.{ext}', dpi=180, bbox_inches='tight')
        plt.close(fig)
    fig, axes = plt.subplots(1, 3, figsize=(18, 7))
    projections = [(0, 1, 'Z', 'Y'), (2, 1, 'X', 'Y'), (2, 0, 'X', 'Z')]
    for ax, (h, v, hx, vx) in zip(axes, projections):
        for row in upper[:3]:
            lines = [points[branches[i-1]['nodes']][:, [h, v]] for i in row['branch_ids']]
            ax.add_collection(LineCollection(lines, colors='#d8dfe2', linewidths=1, zorder=0))
        for row in records[::-1]:
            lines = [points[branches[i-1]['nodes']][:, [h, v]] for i in row['branch_ids']]
            ax.add_collection(LineCollection(lines, colors=row['color'], linewidths=1.8 if row['component_id'] <= 5 else .9))
        ax.autoscale(); ax.invert_yaxis(); ax.set_aspect('equal')
        ax.set(xlabel=f'Global {hx} (µm)', ylabel=f'Global {vx} (µm)')
        if v == 1:
            ax.axhline(summary['existing_upper_lower_boundary_global_y_um'], color='#9b7e57', linestyle=':', linewidth=1)
        for row in records[:5]:
            c = np.array(row['centroid_global_xyz_nm'])[::-1]/1000
            ax.annotate(str(row['component_id']), (c[h], c[v]), xytext=(5, 5), textcoords='offset points', color=row['color'], weight='bold')
    handles = [Line2D([0], [0], color=COLORS[i], lw=3, label=f'Lower CC {i}') for i in range(1, 6)]
    handles += [Line2D([0], [0], color=TAIL, lw=2, label='Other lower CCs'), Line2D([0], [0], color='#d8dfe2', lw=2, label='Top 3 upper CCs: context')]
    fig.legend(handles=handles, loc='lower center', ncol=4)
    fig.suptitle('Lower-category connected components: substantial middle components remain\nDotted line: existing classifier Y boundary; all original classes unchanged')
    fig.tight_layout(rect=[0, .12, 1, .9]); save(fig, 'lower_components_spatial')
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    score = np.array([r['score_length_times_radius_um2'] for r in records]); colors = [r['color'] for r in records]
    axes[0].bar(np.arange(1, len(records)+1), score, color=colors)
    axes[0].set(yscale='log', xlabel='CC rank by Σ Lr', ylabel='Σ Lr (µm²)', title='54 CCs: size distribution')
    axes[1].scatter(score, [r['centroid_y_global_um'] for r in records], color=colors, s=45)
    axes[1].set(xscale='log', xlabel='Σ Lr (µm²)', ylabel='CC center: global Y (µm)', title='Large CCs occupy different depths')
    for i, r in enumerate(records[:5]):
        axes[1].annotate(str(i+1), (score[i], r['centroid_y_global_um']), xytext=(5, 5), textcoords='offset points')
    axes[1].invert_yaxis(); fig.tight_layout(); save(fig, 'lower_components_sizes')


def finish_report():
    import markdown
    rows = json.loads((OUT / 'components.json').read_text())
    summary = json.loads((OUT / 'summary.json').read_text())
    validation = json.loads((OUT / 'validation.json').read_text())
    status = json.loads((OUT / 'status.json').read_text())
    table_rows = '\n'.join(f"| {r['component_id']} | {r['branches']} | {r['total_length_um']:.1f} | {100*r['score_fraction']:.2f}% | {r['centroid_y_global_um']:.1f} | {r['bounds_global_xyz_nm'][0][1]/1000:.1f}–{r['bounds_global_xyz_nm'][1][1]/1000:.1f} |" for r in rows[:10])
    anchors = '\n'.join(f"| {r['component_id']} | {', '.join(str(round(x)) for x in r['inspection_node_global_xyz_nm'])} |" for r in rows[:5])
    report = f'''# Lower-category component inspection — November 8, 2026

The lower category differs materially from the upper category. **151 lower-category branches form 54 strict skeleton connected components.** Large components occur both near the bottom and in the middle. The second-largest component is a 24-branch, 616.4-µm structure centered at global Y = 809.7 µm; it is not a tiny size outlier. Its anatomical identity is not established by this analysis.

This extends the preceding upper-only inspection in response to Tim's observation of sizeable middle components. The capillary split and all other labels remain fixed.

## Same component definition and score

Only class-3 branch edges participate. Shared junction endpoints connect them even when the saved node branch owner is zero. Connections through another class do not join two CCs. Rank uses **S = Σ(branch length × existing branch median radius)**, exactly as for the upper inspection. This has units µm² and is a size proxy. Center coordinates weight each centerline segment by its length times the branch median radius.

| CC rank | Branches | Total length (µm) | Share of lower S | Center Y (µm) | Full Y extent (µm) |
|---|---:|---:|---:|---:|---:|
{table_rows}

The top ten lower CCs contain **77.34% of S**, compared with **90.73%** for the upper category. Their Y centers span **756.9–1107.8 µm**, compared with **275.0–385.8 µm** for the upper top ten. CCs 2 and 5 together contribute **16.48% of lower S**, centered at Y = 809.7 and 815.9 µm. The accepted skeleton's global Y extent is 262.7–1159.4 µm.

![Lower CCs; pale upper skeletons provide spatial context](lower_components_spatial.png)

## Why the current label includes the middle

The frozen hierarchy first chooses noncapillary candidates, then separates axial/transverse direction and smaller/larger radius. Finally, **every thick transverse candidate is assigned to one of two Y groups**. The current boundary is global **Y = 643.49 µm**, with relative radius cutoff **4.056 µm** and absolute Y-alignment boundary **0.5125**. Within the initial noncapillary group, the lower label means radius at least 4.056 µm, absolute Y alignment below 0.5125, and branch-position Y on the higher side of 643.49 µm. Reconstructing this rule exactly reproduces all 151 class-3 labels.

Thus “lower” currently means the deeper of two positional groups; it does not require membership in a bottom trunk, a coherent bottom layer, or proximity along the graph to a bottom seed. Middle horizontal sections can meet the rule. Their large size alone neither establishes a bottom-trunk identity nor makes them removable dust.

## Two distinct connectivity cases

**Short connector at the bottom:** CCs 1 and 3 connect through existing branch **8497**, currently class 4 (penetrating). It is **2.928 µm long**, with median radius **8.606 µm** and absolute Y alignment **0.5774**, just above the fitted direction boundary. Its endpoints, global XYZ nm, are **(525824, 1107200, 817920)** and **(524544, 1105920, 819200)**. This shows directly how a short orientation-based label interrupts the bottom thick structure. No connector was relabeled or merged; this is a concrete candidate for contextual label correction.

**Large middle component:** CC 2 requires at least **14 intervening branches** to reach CC 1 through the current noncapillary branch graph. One path with that minimum branch count contains **898.4 µm** of intervening branch length. This is not a one-branch interruption at the bottom junction. It also reaches the top-three upper CC seeds via 12 intervening branches. These are shortest paths by branch-adjacency count, not shortest physical paths, parent/child assignments, flow directions, or anatomical identities.

CC 4, despite its bottom position and substantial size, has no route to CC 1 using only current noncapillary labels. A path in the complete network would pass through currently capillary-like branches. Therefore a future cleanup should allow multiple bottom seeds rather than demanding reachability to one largest seed. All direct neighbor classes and the diagnostic paths are saved in [components.json](components.json).

The next method should distinguish selecting confident bottom trunks from classifying other large structures. Use component size and depth jointly for multiple seed candidates; then inspect continuity and branch depth around those seeds. Middle components should remain unresolved noncapillary structures until connectivity and geometry justify a subclass, rather than being discarded for being away from the bottom. This is a proposal, not an applied rule; no fixed Y cutoff or depth propagation was introduced here.

![Component sizes versus depth](lower_components_sizes.png)

## Viewer locations and artifacts

These inspection locations are actual existing skeleton nodes near the component's weighted center, not arithmetic centroids that may lie off the skeleton. Units are global XYZ nm.

| CC rank | Inspection coordinate X, Y, Z (nm) |
|---|---|
{anchors}

- [precomputed_skeletons/](precomputed_skeletons/) has 54 separate segments, with `lower_component` attributes. IDs are size ranks. [component_legend.json](component_legend.json) records the colors used here; these CC colors are not anatomical class colors.
- [components.csv](components.csv), [branch_components.csv](branch_components.csv), and [components.json](components.json) retain all memberships, scores, bounds, actual-node inspection positions, and connection diagnostics.
- [lower_components.npz](lower_components.npz) contains only the selected geometry in local ZYX nm, radii, component IDs and original cleaned-node IDs. Figure PDF copies accompany the PNGs.

## Validation and provenance

No dense volume was opened. Existing saved branch-territory voxel counts sum to **10,865,169**, exactly the frozen lower-category voxel total. The top ten CCs contain **83.29%** of these voxels. S versus cached assigned voxel count has **Spearman correlation 0.822**. These are inherited branch territories, not independently computed voxel connected components.

All 54 exported skeletons passed readback with exact positions, radii, edges and component attributes, connectedness, and unique coverage of all **{validation['unique_skeleton_edge_coverage']:,} selected edges**. Skeleton CCs agree with the induced branch-connectivity graph. All source graph, branch, classification, count and upper-component hashes were checked before and after. Runtime through analysis/export/validation was **{status['seconds']:.2f} seconds**, followed by report generation. [plan.json](plan.json), [summary.json](summary.json), and [validation.json](validation.json) retain details. Source snapshots and artifact hashes accompany this report.

There was no anatomical annotation fitting, new classification, capillary-label change, gap bridging, pruning, junction merging, depth propagation or dense segmentation.
'''
    (OUT / 'README.md').write_text(report)
    (OUT / 'README.html').write_text('<!doctype html><meta charset="utf-8"><title>Lower vessel components</title>'
        '<style>body{font:16px/1.6 system-ui;max-width:1100px;margin:35px auto;padding:0 24px;color:#263238}'
        'img{max-width:100%}table{border-collapse:collapse}td,th{padding:5px 12px;border:1px solid #ddd}</style>'
        + markdown.markdown(report, extensions=['tables', 'fenced_code']))
    repo = Path(__file__).resolve().parents[1]
    for rel in ['scripts/inspect_lower_transverse_components.py', 'scripts/inspect_upper_transverse_components.py',
                'src/VesselEMPy/attributes.py', 'src/VesselEMPy/io.py']:
        target = OUT / 'source_snapshot' / rel; target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(repo / rel, target)
    write_json(OUT / 'artifact_sha256.json', {str(p.relative_to(OUT)): digest_file(p) for p in sorted(OUT.rglob('*'))
        if p.is_file() and p.name != 'artifact_sha256.json'})


if __name__ == '__main__':
    main()
