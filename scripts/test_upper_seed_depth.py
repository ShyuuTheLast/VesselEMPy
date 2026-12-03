#!/usr/bin/env python3
"""Test graph distance from frozen upper CC seeds, without changing labels."""
from VesselEMPy.research_paths import research_path
from collections import deque
import json
from pathlib import Path
import shutil
import time

import networkx as nx
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import dijkstra
from scipy.stats import spearmanr

from VesselEMPy.io import digest_file, load_arrays, save_arrays
from VesselEMPy.analysis_io import write_json
from VesselEMPy.analysis_io import table

PAPER = research_path('paper') / 'analysis'
FIT = PAPER / 'cleaned_classification_k2_k3_2026-11-07'
UPPER = PAPER / 'upper_transverse_components_2026-11-08'
LOWER = PAPER / 'lower_transverse_components_2026-11-08'
OUT = PAPER / 'upper_seed_depth_2026-11-08'
OFFSET = np.array([282112., 245760., 316160.])


def quantile(values, weights, fractions=(.1, .5, .9)):
    order = np.argsort(values); values = np.asarray(values)[order]
    cumulative = np.cumsum(np.asarray(weights)[order])
    return values[np.searchsorted(cumulative, cumulative[-1]*np.asarray(fractions))]


def distances(branches, bg, allowed, seeds):
    """Branch-adjacency hops and independently computed endpoint distances."""
    n = len(branches); allowed_ids = np.flatnonzero(allowed)+1
    sub = bg.subgraph(allowed_ids); hops = np.full(n, -1, np.int32)
    queue = deque(sorted(seeds)); hops[np.asarray(seeds)-1] = 0
    while queue:
        current = queue.popleft()
        for neighbor in sub[current]:
            if hops[neighbor-1] < 0:
                hops[neighbor-1] = hops[current-1]+1; queue.append(neighbor)
    endpoints = nx.Graph()
    for i in allowed_ids:
        b = branches[i-1]; u, v = b['nodes'][0], b['nodes'][-1]; length = b['length_nm']/1000
        if not endpoints.has_edge(u, v) or length < endpoints[u][v]['length_um']:
            endpoints.add_edge(u, v, length_um=length)
    source_nodes = sorted({v for i in seeds for v in (branches[i-1]['nodes'][0], branches[i-1]['nodes'][-1])})
    endpoint_hops = nx.multi_source_dijkstra_path_length(endpoints, source_nodes, weight=None)
    endpoint_um = nx.multi_source_dijkstra_path_length(endpoints, source_nodes, weight='length_um')
    check = np.full(n, -1, np.int32); entry = np.full(n, np.nan); midpoint = entry.copy()
    for i in allowed_ids:
        b = branches[i-1]; u, v = b['nodes'][0], b['nodes'][-1]
        if u not in endpoint_hops:
            continue
        check[i-1] = min(endpoint_hops[u], endpoint_hops[v])+1
        entry[i-1] = min(endpoint_um[u], endpoint_um[v])
        midpoint[i-1] = entry[i-1]+b['length_nm']/2000
    check[np.asarray(seeds)-1] = 0; entry[np.asarray(seeds)-1] = 0; midpoint[np.asarray(seeds)-1] = 0
    assert np.array_equal(check, hops)
    for u, v in sub.edges:
        if hops[u-1] >= 0:
            assert hops[v-1] >= 0 and abs(hops[u-1]-hops[v-1]) <= 1
    return dict(hops=hops, physical_entry_um=entry, physical_midpoint_um=midpoint,
                endpoint_um=endpoint_um, endpoint_hops=endpoint_hops)


def outward_peaks(bg, hops):
    """Max distance reachable without decreasing BFS depth; this is not flow."""
    reachable = np.flatnonzero(hops >= 0)+1
    uf = nx.utils.UnionFind(reachable)
    for u, v in bg.edges:
        if hops[u-1] >= 0 and hops[u-1] == hops[v-1]:
            uf.union(u, v)
    successors = {uf[u]: set() for u in reachable}
    for u, v in bg.edges:
        if min(hops[u-1], hops[v-1]) < 0 or hops[u-1] == hops[v-1]:
            continue
        if hops[u-1] > hops[v-1]:
            u, v = v, u
        successors[uf[u]].add(uf[v])
    peak = {}
    for root in sorted(successors, key=lambda u: hops[u-1], reverse=True):
        peak[root] = max([int(hops[root-1])]+[peak[v] for v in successors[root]])
    result = np.full(len(hops), -1, np.int32)
    for u in reachable:
        result[u-1] = peak[uf[u]]
    return result


def cc_statistics(components, branches, result, peak, thick):
    hops = result['hops']; records = []
    for c in components:
        ids = np.array(c['branch_ids'])-1; good = hops[ids] >= 0
        weights = np.array([branches[i]['length_nm']/1000 for i in ids])
        row = dict(component_id=c['component_id'], branches=c['branches'], total_length_um=c['total_length_um'],
            score_length_times_radius_um2=c['score_length_times_radius_um2'],
            mean_radius_um=c['length_weighted_radius_um'], centroid_y_global_um=c['centroid_y_global_um'],
            reachable_branches=int(good.sum()), reachable_length_fraction=float(weights[good].sum()/weights.sum()))
        if not good.any():
            row.update(hops_min=None, hops_p10=None, hops_median=None, hops_p90=None, hops_max=None,
                physical_entry_um=None, physical_midpoint_median_um=None,
                branches_farther_than_component_max=None, outward_peak_hops=None)
        else:
            ids = ids[good]; weights = weights[good]; q = quantile(hops[ids], weights)
            maximum = int(hops[ids].max()); median = int(q[1])
            row.update(hops_min=int(hops[ids].min()), hops_p10=int(q[0]), hops_median=median,
                hops_p90=int(q[2]), hops_max=maximum,
                physical_entry_um=float(result['physical_entry_um'][ids].min()),
                physical_midpoint_median_um=float(quantile(result['physical_midpoint_um'][ids], weights)[1]),
                physical_midpoint_mean_um=float(np.average(result['physical_midpoint_um'][ids], weights=weights)),
                branches_farther_than_component_max=int(np.sum(hops > maximum)),
                thick_branches_farther_than_component_max=int(np.sum(thick & (hops > maximum))),
                thick_branch_depth_cdf_at_cc_median=float(np.mean(hops[thick & (hops >= 0)] <= median)),
                outward_peak_hops=int(peak[ids].max()))
        records.append(row)
    return records


def main():
    started = time.perf_counter()
    if OUT.exists():
        raise FileExistsError('Preserve existing results; select a new output path.')
    OUT.mkdir(parents=True)
    fit_info = json.loads((FIT / 'fit_results.json').read_text())
    hashes = {str(FIT / 'classification_fit.npz'): fit_info['frozen_sha256'],
              **{p: h for p, h in fit_info['input_sha256'].items() if '/graph/' in p}}
    for path in [FIT / 'graph/metrics.json', UPPER / 'components.json', LOWER / 'components.json']:
        hashes[str(path)] = digest_file(path)
    for path, sha in hashes.items():
        assert digest_file(path) == sha
    write_json(OUT / 'plan.json', dict(input_sha256=hashes,
        hypothesis='Lower trunks should be farther in branch hops from confident upper components than false middle lower candidates; compare depth with size, radius and Y.',
        primary_seeds='All branches in the three largest frozen upper CCs; seed branches have hop distance zero.',
        sensitivity_seeds='All branches in the ten largest frozen upper CCs.',
        primary_graph='Full undirected branch graph, including capillaries as paths; labels remain fixed.',
        control_graph='Current noncapillary branches only. Unreachable is missing, never infinite depth evidence.',
        primary_distance='Shortest number of branch-adjacency transitions to any seed branch.',
        component_summary='Entry minimum, branch-length-weighted p10/median/p90, and maximum. Physical control uses shortest centerline path to branch arc midpoint.',
        strict_test='For each lower CC, test whether any branch is farther than even that CC maximum. Also test farther branches reachable on nondecreasing hop paths.',
        scope='Read-only experiment: no classifier fitting, human annotation use, graph edits, capillary changes, pruning, segmentation, or dense mask reads.'))
    branches = json.loads((FIT / 'graph/branches.json').read_text())
    metrics = json.loads((FIT / 'graph/metrics.json').read_text())
    upper = json.loads((UPPER / 'components.json').read_text()); lower = json.loads((LOWER / 'components.json').read_text())
    with np.load(FIT / 'classification_fit.npz') as f:
        labels = f['hierarchy_k2']; radii = f['radius_median_um']; positions = f['position_zyx_um']+OFFSET[::-1]/1000
    n = len(branches); bg = nx.Graph(); bg.add_nodes_from(range(1, n+1)); bg.add_edges_from(metrics['connectivity_edges'])
    assert nx.is_connected(bg)
    thick = (labels != 1) & (radii >= fit_info['variants']['2']['secondary']['transverse_size_threshold_um'])
    results = {}; cc_rows = {}; cases = {}; arrays = dict(branch_ids=np.arange(1, n+1), original_class=labels)
    for seed_count in [3, 10]:
        seeds = sorted(i for c in upper[:seed_count] for i in c['branch_ids'])
        for mode in ['full', 'noncap']:
            key = f'upper{seed_count}_{mode}'; allowed = np.ones(n, bool) if mode == 'full' else labels != 1
            result = distances(branches, bg, allowed, seeds); peak = outward_peaks(bg, result['hops'])
            rows = cc_statistics(lower, branches, result, peak, thick)
            results[key] = result; cc_rows[key] = rows
            arrays[key+'_hops'] = result['hops']; arrays[key+'_physical_midpoint_um'] = result['physical_midpoint_um']
            finite = [r for r in rows if r['hops_median'] is not None]
            max_hops = int(result['hops'].max()); farthest = np.flatnonzero(result['hops'] == max_hops)
            correlation = {}
            for distance in ['hops_median', 'physical_midpoint_median_um']:
                correlation[distance] = {feature: float(spearmanr([r[distance] for r in finite], [r[feature] for r in finite]).statistic)
                    for feature in ['centroid_y_global_um', 'mean_radius_um', 'score_length_times_radius_um2']}
            cases[key] = dict(seed_cc_count=seed_count, seed_branches=len(seeds), seed_branch_ids=seeds,
                graph_mode=mode, reachable_branches=int(np.sum(result['hops'] >= 0)), allowed_branches=int(allowed.sum()),
                reachable_lower_ccs=len(finite), global_max_hops=max_hops,
                farthest_branches=[dict(branch_id=int(i+1), class_id=int(labels[i]), radius_um=float(radii[i]),
                    global_xyz_um=positions[i, ::-1].tolist()) for i in farthest],
                lower_ccs_with_any_farther_branch=sum(r['branches_farther_than_component_max'] > 0 for r in finite),
                lower_ccs_with_farther_outward_branch=sum(r['outward_peak_hops'] > r['hops_max'] for r in finite),
                correlations_spearman=correlation)
            print(json.dumps(dict(stage='distances', case=key, reached=cases[key]['reachable_branches'], max_hops=max_hops)), flush=True)
    save_arrays(OUT / 'branch_depths.npz', **arrays)
    table(OUT / 'component_depths.csv', [dict(case=key, **r) for key, rows in cc_rows.items() for r in rows])
    write_json(OUT / 'component_depths.json', cc_rows)
    primary = cases['upper3_full']; base = results['upper3_full']
    primary_rows = cc_rows['upper3_full']; expanded = cc_rows['upper10_full']
    sensitivity = dict(lower_cc_median_hop_rank_correlation=float(spearmanr([r['hops_median'] for r in primary_rows], [r['hops_median'] for r in expanded]).statistic),
        lower_cc_median_absolute_hop_change=float(np.median([abs(a['hops_median']-b['hops_median']) for a, b in zip(primary_rows, expanded)])),
        lower_cc_maximum_median_hop_change=max(abs(a['hops_median']-b['hops_median']) for a, b in zip(primary_rows, expanded)),
        top_five=[dict(cc=a['component_id'], top3_hops=a['hops_median'], top10_hops=b['hops_median']) for a, b in zip(primary_rows[:5], expanded[:5])])
    lower_lut = np.zeros(n+1, np.uint32)
    for c in lower:
        lower_lut[c['branch_ids']] = c['component_id']
    table(OUT / 'branch_depths.csv', [dict(branch_id=i+1, class_id=int(labels[i]), lower_cc=int(lower_lut[i+1]),
        radius_um=float(radii[i]), length_um=branches[i]['length_nm']/1000,
        global_x_um=float(positions[i, 2]), global_y_um=float(positions[i, 1]), global_z_um=float(positions[i, 0]),
        **{key+'_hops': int(r['hops'][i]) if r['hops'][i] >= 0 else '' for key, r in results.items()},
        **{key+'_physical_midpoint_um': float(r['physical_midpoint_um'][i]) if np.isfinite(r['physical_midpoint_um'][i]) else '' for key, r in results.items()}) for i in range(n)])
    # Independent geodesic validation on every edge of the original 2-million-node skeleton.
    graph = load_arrays(FIT / 'graph/graph.npz'); vertices = graph['vertices'].astype(np.float64)
    edges = graph['edges']; edge_lengths = np.linalg.norm(vertices[edges[:, 0]]-vertices[edges[:, 1]], axis=1)/1000
    matrix = sparse.csr_matrix((np.r_[edge_lengths, edge_lengths],
        (np.r_[edges[:, 0], edges[:, 1]], np.r_[edges[:, 1], edges[:, 0]])), shape=(len(vertices), len(vertices)))
    seeds = primary['seed_branch_ids']; source_nodes = np.unique(np.concatenate([branches[i-1]['nodes'] for i in seeds]))
    node_um = dijkstra(matrix, directed=False, indices=source_nodes, min_only=True)
    del matrix
    predicted = np.full(len(vertices), np.inf); node_hops = np.full(len(vertices), np.iinfo(np.int32).max, np.int32)
    seed_set = set(seeds)
    for b in branches:
        nodes = np.asarray(b['nodes']); ds = np.linalg.norm(np.diff(vertices[nodes], axis=0), axis=1)/1000
        arc = np.r_[0., np.cumsum(ds)]; length = b['length_nm']/1000
        assert np.isclose(arc[-1], length)
        distance = np.zeros(len(nodes)) if b['id'] in seed_set else np.minimum(
            base['endpoint_um'][int(nodes[0])]+arc, base['endpoint_um'][int(nodes[-1])]+length-arc)
        predicted[nodes] = np.minimum(predicted[nodes], distance)
        node_hops[nodes] = np.minimum(node_hops[nodes], base['hops'][b['id']-1])
    error = float(np.max(np.abs(predicted-node_um)))
    assert error < .005 and np.all(np.isfinite(node_um)) and np.max(node_hops) <= primary['global_max_hops']
    assert np.all(node_hops[source_nodes] == 0) and np.all(node_um[source_nodes] == 0)
    save_arrays(OUT / 'node_depths.npz', upper_seed_hops=node_hops, upper_geodesic_um=node_um.astype(np.float32))
    print(json.dumps(dict(stage='independent_geodesic_validation', max_error_um=error, nodes=len(vertices))), flush=True)
    exported = export_skeletons(graph, branches, lower, upper[:3], node_hops, node_um)
    summary = dict(cases=cases, seed_sensitivity=sensitivity, primary_lower_top_ten=primary_rows[:10],
        primary_full_vs_noncap_median_hop_rank_correlation=float(spearmanr(
            [a['hops_median'] for a, b in zip(primary_rows, cc_rows['upper3_noncap']) if b['hops_median'] is not None],
            [b['hops_median'] for b in cc_rows['upper3_noncap'] if b['hops_median'] is not None]).statistic),
        no_labels_changed=True, no_dense_volume_read=True, no_anatomical_annotations=True)
    write_json(OUT / 'summary.json', summary)
    plots(branches, vertices, lower, upper[:3], results, cc_rows, summary)
    for path, sha in hashes.items():
        assert digest_file(path) == sha
    write_json(OUT / 'validation.json', dict(all_input_hashes_unchanged=True,
        branch_bfs_equals_independent_endpoint_hops_all_four_cases=True,
        physical_endpoint_compression_matches_full_skeleton_dijkstra=True,
        max_physical_validation_error_um=error, source_node_count=len(source_nodes), graph_node_count=len(vertices),
        all_nodes_reachable_primary=True, seed_depth_zero=True, original_classes_unchanged=True,
        all_exported_skeletons_read_back=True, exported_skeleton_count=exported))
    write_json(OUT / 'status.json', dict(status='complete', seconds=time.perf_counter()-started))
    finish_report()
    print(json.dumps(dict(stage='complete', output=str(OUT), primary=primary, sensitivity=sensitivity)), flush=True)


def export_skeletons(graph, branches, lower, upper, node_hops, node_um):
    from cloudvolume import Skeleton
    destination = OUT / 'precomputed_skeletons'; destination.mkdir()
    attrs = [dict(id='radius', data_type='float32', num_components=1),
        dict(id='upper_hops', data_type='float32', num_components=1),
        dict(id='upper_path_um', data_type='float32', num_components=1)]
    write_json(destination / 'info', {'@type': 'neuroglancer_skeletons',
        'transform': [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0], 'vertex_attributes': attrs})
    legend = []
    for group, components in [('lower', lower), ('upper_seed', upper)]:
        for c in components:
            sid = c['component_id'] if group == 'lower' else 1000+c['component_id']
            edges = np.concatenate([np.column_stack([branches[i-1]['nodes'][:-1], branches[i-1]['nodes'][1:]]) for i in c['branch_ids']])
            nodes, inverse = np.unique(edges, return_inverse=True)
            sk = Skeleton(vertices=(graph['vertices'][nodes, ::-1]+OFFSET).astype(np.float32),
                edges=inverse.reshape(-1, 2).astype(np.uint32), radii=graph['radius'][nodes].astype(np.float32),
                segid=sid, space='physical', extra_attributes=attrs)
            sk.upper_hops = node_hops[nodes].astype(np.float32); sk.upper_path_um = node_um[nodes].astype(np.float32)
            path = destination / str(sid); path.write_bytes(sk.to_precomputed())
            check = Skeleton.from_precomputed(path.read_bytes(), segid=sid, vertex_attributes=attrs)
            for field in ['vertices', 'edges', 'radii', 'upper_hops', 'upper_path_um']:
                assert np.array_equal(getattr(check, field), getattr(sk, field))
            legend.append(dict(id=sid, name=f'{group} CC {c["component_id"]}', branch_ids=c['branch_ids']))
    write_json(OUT / 'skeleton_legend.json', dict(segments=legend,
        note='Original CC geometry; IDs 1–54 are lower candidates, 1001–1003 upper seeds. Attributes are distances, not new classes. Junction hop attribute is the minimum among incident branch hops.'))
    return len(legend)


def plots(branches, vertices, lower, upper, results, cc_rows, summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    points = vertices/1000+OFFSET[::-1]/1000; base = results['upper3_full']['hops']
    fig, axes = plt.subplots(1, 2, figsize=(14, 7), constrained_layout=True)
    norm = plt.Normalize(0, int(base.max())); cmap = plt.get_cmap('viridis')
    for ax, h, name in [(axes[0], 0, 'Z'), (axes[1], 2, 'X')]:
        for c in upper:
            lines = [points[branches[i-1]['nodes']][:, [h, 1]] for i in c['branch_ids']]
            ax.add_collection(LineCollection(lines, colors='#444444', linewidths=1.1))
        for c in lower:
            lines = [points[branches[i-1]['nodes']][:, [h, 1]] for i in c['branch_ids']]
            colors = [cmap(norm(base[i-1])) for i in c['branch_ids']]
            ax.add_collection(LineCollection(lines, colors=colors, linewidths=1.8))
            if c['component_id'] <= 5:
                center = np.array(c['centroid_global_xyz_nm'])[::-1]/1000
                ax.annotate(str(c['component_id']), (center[h], center[1]), xytext=(5, 5), textcoords='offset points')
        ax.autoscale(); ax.invert_yaxis(); ax.set_aspect('equal')
        ax.set(xlabel=f'Global {name} (µm)', ylabel='Global Y (µm)')
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes, shrink=.7, label='Shortest branch hops from upper seeds')
    fig.suptitle('Graph depth from the three largest upper CCs\nBlack: upper seeds; colored: original lower candidates; numbers: lower CC ranks')
    for ext in ['png', 'pdf']:
        fig.savefig(OUT / f'lower_graph_depth_spatial.{ext}', dpi=180, bbox_inches='tight')
    plt.close(fig)
    rows = cc_rows['upper3_full']; more = cc_rows['upper10_full']; fig, axes = plt.subplots(1, 3, figsize=(17, 5))
    colors = ['#6552a5', '#d87918', '#287eb8', '#219d91', '#c34c60']+['#8b979e']*49
    for i, (a, b) in enumerate(zip(rows[:10], more[:10])):
        axes[0].plot([a['hops_min'], a['hops_max']], [i, i], color=colors[i], lw=3)
        axes[0].scatter(a['hops_median'], i, color=colors[i], s=50, zorder=3)
        axes[0].scatter(b['hops_median'], i, color='black', marker='x', s=40, zorder=4)
    axes[0].set(yticks=range(10), yticklabels=[f'CC {i+1}' for i in range(10)], xlabel='Branch hops from upper seeds', title='Top lower CCs: min, median, max')
    axes[0].invert_yaxis(); axes[0].legend(handles=[Line2D([0], [0], marker='o', color='#888', label='Top 3 upper seeds'),
        Line2D([0], [0], marker='x', color='black', lw=0, label='Top 10 upper seeds: median')], fontsize=8)
    score = np.array([r['score_length_times_radius_um2'] for r in rows]); sizes = 15+180*score/score.max()
    axes[1].scatter([r['hops_median'] for r in rows], [r['centroid_y_global_um'] for r in rows], s=sizes, color=colors)
    for r in rows[:5]:
        axes[1].annotate(str(r['component_id']), (r['hops_median'], r['centroid_y_global_um']), xytext=(5, 4), textcoords='offset points')
    axes[1].invert_yaxis(); axes[1].set(xlabel='Length-weighted median branch hops', ylabel='CC center: global Y (µm)', title='Depth versus position; dot area reflects ΣLr')
    axes[2].scatter([r['hops_median'] for r in rows], [r['mean_radius_um'] for r in rows], s=sizes, color=colors)
    axes[2].set(xlabel='Length-weighted median branch hops', ylabel='Length-weighted mean branch radius (µm)', title='Depth supplies information distinct from thickness')
    fig.tight_layout()
    for ext in ['png', 'pdf']:
        fig.savefig(OUT / f'depth_size_position_comparison.{ext}', dpi=180, bbox_inches='tight')
    plt.close(fig)


def finish_report():
    import markdown
    summary = json.loads((OUT / 'summary.json').read_text())
    rows = json.loads((OUT / 'component_depths.json').read_text())
    primary = summary['cases']['upper3_full']; main = rows['upper3_full']
    comparison = rows['upper10_full']; control = rows['upper3_noncap']
    validation = json.loads((OUT / 'validation.json').read_text())
    status = json.loads((OUT / 'status.json').read_text())
    table_rows = '\n'.join(f"| {r['component_id']} | {r['centroid_y_global_um']:.1f} | {r['mean_radius_um']:.2f} | {r['hops_min']} / **{r['hops_median']}** / {r['hops_max']} | {r['physical_midpoint_median_um']:.1f} | {100*r['thick_branch_depth_cdf_at_cc_median']:.1f}% |" for r in main[:10])
    seed_rows = '\n'.join(f"| {a['component_id']} | {a['hops_median']} | {b['hops_median']} | {c['hops_median'] if c['hops_median'] is not None else 'unreachable'} |" for a, b, c in zip(main[:5], comparison[:5], control[:5]))
    report = f'''# Graph depth from confident upper components — November 8, 2026

Tim proposes that bottom trunks should be among the structures farthest from confident upper vessels in graph degree, with intermediate false-lower candidates closer. **Relative graph depth supports this for the main inspected components.** Bottom CCs 1/3/4 have typical depths **17/19/27 hops**, versus **12/13 hops** for middle CCs 2/5. Their physical path distances give the same bottom-versus-middle separation. The literal rule that any farther branch invalidates a lower CC is too strong: it rejects every current lower CC, including the obvious bottom examples.

## Definitions fixed before the saved test

“Degree away” is interpreted as shortest **branch-hop distance**, not the number of neighbors of a junction, a longest path through cycles, or a flow order. All **66 branches in the three largest frozen upper CCs** are seeds at zero. A hop crosses from one branch to another sharing a junction. The primary calculation includes the full **13,037-branch** network; capillary labels remain fixed but those branches can carry paths.

The seed sensitivity expands to the largest ten upper CCs (**90 branches**). A separate control allows only the current noncapillary branches. Unreachable components in that control are missing data, never evidence of extremely large depth. No position, radius, orientation, lower labels or human annotations enter path costs. Existing lower CC memberships are only the groups over which results are summarized.

Each CC has minimum entry depth, branch-length-weighted median, and maximum depth. The physical control is a separate shortest path measured along actual skeleton arc length, starting from any point in the seed skeletons. For its CC summary, each branch is represented by distance to its arc midpoint and weighted by branch length. It is not Euclidean displacement, and it need not use the same route as the fewest-hop path.

## Main result

| Lower CC | Global Y center (µm) | Mean radius (µm) | Hops: min / median / max | Median path distance (µm) | Thick-branch depth CDF at median |
|---|---:|---:|---:|---:|---:|
{table_rows}

Mean radius is the preceding length-weighted branch-median radius. The final column describes where the CC's median depth falls among **663 existing thick noncapillary branches** (radius at least the frozen 4.056-µm boundary): the fraction of those branches with depth at or below the CC median. It is a descriptive percentile-like rank, not a confidence probability or an applied cutoff. Bottom CCs 1/3/4 occupy the **89.6th/95.8th/99.7th** CDF levels, versus **67.3rd/74.7th** for middle CCs 2/5.

Across all **54 lower CCs**, Spearman correlations are:

| Measurement | Global Y position | Mean radius | Size score ΣLr |
|---|---:|---:|---:|
| Median branch hops | **0.632** | -0.149 | 0.214 |
| Median physical path distance | **0.861** | -0.172 | 0.224 |

The expected positional association is present. Thickness does not increase monotonically with depth, and component size has only a weak association. Depth therefore supplies additional geometric context rather than replacing radius or component size. These are descriptive associations between connected fragments from one volume, not independent anatomical validation.

![Lower candidates colored by branch-hop distance, with black upper seeds](lower_graph_depth_spatial.png)

## Why the strict farthest-only test fails

The global maximum is **36 hops**, attained by branches **1234 and 1349**, both currently capillary-like, with radii **1.81 and 2.20 µm** and Y positions **1064.7 and 1076.4 µm**. Every lower CC has at least one branch farther than even that CC's maximum depth. Thus the literal global rule rejects **54/54** candidates.

This is not only a comparison against another region of the volume. Allowing traversal along paths whose BFS depth never decreases, **all 54/54** still have a farther continuation beyond their own maximum. Equal-depth plateaus are allowed; no anatomical flow direction is inferred. For example, CC 1 spans 15–19 hops and has outward continuations reaching 27; CC 3 spans 18–20 and has continuations reaching 23. A bottom trunk need not be a terminal point of the graph: smaller connected branches can extend beyond it in hop count.

Even restricting the comparator to thick branches does not require all bottom CCs to share one global maximum: there are **28** thick branches beyond CC 1's maximum and **20** beyond CC 3's, while CC 4 is farther still. The useful signal is relative depth of a substantial component, considered with position/thickness, rather than absence of every more distant branch.

## Seed and path-domain checks

| Lower CC | Top-three upper seeds, full graph | Top-ten upper seeds, full graph | Top-three seeds, noncapillary paths only |
|---|---:|---:|---:|
{seed_rows}

All five leading CC medians are unchanged when the seed set expands. Across all 54 candidates, seed-set median-hop rank correlation is **0.927**, the median absolute change is **0 hops**, and the maximum change is **9 hops**. Some smaller components are seed-sensitive, so stability of these five examples is not universal invariance.

The noncapillary-only control reaches **2,402/3,875** branches and **46/54** lower CCs. Eight lower components, including bottom CC 4, are unreachable under the current capillary split. Its maximum is 84 hops, on a smaller penetrating candidate at Y ≈703 µm, illustrating long detours introduced by restricting the path network. Full-network distances give a more complete measurement while leaving the capillary labels untouched.

![Distance comparisons, sensitivity and position/thickness relationships](depth_size_position_comparison.png)

## Interpretation for the next method

The experiment supports using depth from confident upper vessels as an additional relative feature or ranking for bottom-trunk candidates. Physical path length deserves inclusion alongside hop count because it is less dependent on how many short branches represent a vessel and agrees more strongly with Y in this volume. The current middle CCs rank closer to the upper seeds in both measures. A strict global or outward-maximum requirement would reject the intended bottom structures. No new threshold, classifier or relabeling was fitted or applied in this test.

## Artifacts and validation

- [component_depths.csv](component_depths.csv) and [component_depths.json](component_depths.json): every lower CC in all four seed/path cases.
- [branch_depths.csv](branch_depths.csv) and [branch_depths.npz](branch_depths.npz): distances for all branches, original classes, positions and radius. NPZ hop value **-1** means unreachable/excluded; physical NaN means unavailable. CSV leaves unavailable values blank.
- [node_depths.npz](node_depths.npz): `upper_seed_hops` and `upper_geodesic_um` arrays aligned exactly with source graph node order. Shared-junction hops take the minimum over incident branch hops. These are measurement attributes, not new class assignments.
- [precomputed_skeletons/](precomputed_skeletons/): **57 skeleton segments**. IDs **1–54** retain lower CC ranks; **1001–1003** are upper seeds. Vertex attributes `upper_hops` and `upper_path_um` support distance coloring. [skeleton_legend.json](skeleton_legend.json) lists memberships. Source geometry/radii and global XYZ-nm registration are preserved.
- [plan.json](plan.json), [summary.json](summary.json), and [validation.json](validation.json) record provenance, all controls, and checks. Figures also have PDF copies; source snapshots and artifact hashes accompany the report.

Branch BFS agrees exactly with an independent endpoint-graph hop calculation in all four cases. Compressed-endpoint physical distances were checked against an independent Dijkstra calculation on **all {validation['graph_node_count']:,} original skeleton nodes**, with maximum error **{validation['max_physical_validation_error_um']:.2g} µm**. All **{validation['source_node_count']:,}** primary seed nodes have zero distance. All 57 skeleton exports passed exact geometry/radius/edge/attribute readback. Source graph, branches, labels and previous component tables retain their input hashes.

Analysis, controls, full-skeleton validation and initial figures/export took **{status['seconds']:.2f} seconds**, followed by report finalization. No mask was opened, no capillary label changed, no vessels were joined, and no dense segmentation or annotation-trained fitting was performed.
'''
    (OUT / 'README.md').write_text(report)
    (OUT / 'README.html').write_text('<!doctype html><meta charset="utf-8"><title>Depth from upper vessel components</title>'
        '<style>body{font:16px/1.6 system-ui;max-width:1150px;margin:35px auto;padding:0 24px;color:#263238}'
        'img{max-width:100%}table{border-collapse:collapse}td,th{padding:5px 12px;border:1px solid #ddd}</style>'
        + markdown.markdown(report, extensions=['tables', 'fenced_code']))
    repo = Path(__file__).resolve().parents[1]
    for rel in ['scripts/test_upper_seed_depth.py', 'src/VesselEMPy/io.py']:
        target = OUT / 'source_snapshot' / rel; target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(repo / rel, target)
    write_json(OUT / 'artifact_sha256.json', {str(p.relative_to(OUT)): digest_file(p) for p in sorted(OUT.rglob('*'))
        if p.is_file() and p.name != 'artifact_sha256.json'})


if __name__ == '__main__':
    main()
