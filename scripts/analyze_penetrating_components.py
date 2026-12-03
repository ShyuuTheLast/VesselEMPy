"""Read-only distributions of ORIGINAL category-4 connected components."""

from VesselEMPy.research_paths import research_path
from collections import defaultdict
import csv
import json
from pathlib import Path
import shutil
import time

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
from scipy.signal import find_peaks
from scipy.stats import gaussian_kde, spearmanr
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
import yaml

from VesselEMPy.io import digest_file, load_arrays, write_json

ROOT = research_path('analysis')
OUT = ROOT / 'original_category4_components_2026-11-08'
OFFSET_XYZ_UM = np.array([282.112, 245.760, 316.160])
COLORS = ['#718d9f', '#c66a24']


def table(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def quantiles(values, weights=None, qs=(.1, .25, .5, .75, .9)):
    values = np.asarray(values)
    if weights is None:
        return np.quantile(values, qs).tolist()
    order = np.argsort(values)
    return np.interp(np.asarray(qs) * np.sum(weights), np.cumsum(np.asarray(weights)[order]), values[order]).tolist()


def describe(values):
    values = np.asarray(values)
    return dict(n=len(values), min=float(values.min()), max=float(values.max()),
                **{k: v for k, v in zip(['p10', 'p25', 'median', 'p75', 'p90'], quantiles(values))})


def radius_split(rows, key, logarithmic):
    radius = np.array([r[key] for r in rows])
    x = np.log(radius) if logarithmic else radius
    fit = KMeans(n_clusters=2, n_init=30, random_state=0).fit(x[:, None])
    order = np.argsort(fit.cluster_centers_[:, 0])
    labels = (fit.labels_ == order[1]).astype(int)
    centers = fit.cluster_centers_[order, 0]
    threshold = float(np.exp(centers.mean()) if logarithmic else centers.mean())
    assert np.array_equal(labels.astype(bool), radius > threshold)
    return labels, dict(measurement=key, scale='natural log' if logarithmic else 'raw',
        threshold_um=threshold, centers_um=(np.exp(centers) if logarithmic else centers).tolist(),
        silhouette=float(silhouette_score(x[:, None], labels)),
        note='Diagnostic two-way partition; KMeans always divides the data and does not establish two natural populations.')


def group_summary(rows, labels):
    result = {}
    for label, name in [(0, 'thinner'), (1, 'thicker')]:
        selected = [r for r, group in zip(rows, labels) if group == label]
        removed = [r for r in selected if not r['upper10_retained']]
        result[name] = dict(
            cc_count=len(selected), branches=sum(r['branches'] for r in selected),
            length_um=sum(r['length_um'] for r in selected),
            cached_assigned_volume_um3=sum(r['cached_assigned_volume_um3'] for r in selected),
            score_Lr_um2=sum(r['score_Lr_um2'] for r in selected),
            radius=describe([r['branch_radius_length_weighted_mean_um'] for r in selected]),
            component_length=describe([r['length_um'] for r in selected]),
            component_branches=describe([r['branches'] for r in selected]),
            component_score_Lr=describe([r['score_Lr_um2'] for r in selected]),
            component_assigned_volume=describe([r['cached_assigned_volume_um3'] for r in selected]),
            components_shorter_than_mean_diameter=sum(
                r['length_um'] < 2*r['branch_radius_length_weighted_mean_um'] for r in selected),
            removed_by_upper10=dict(cc_count=len(removed), branches=sum(r['branches'] for r in removed),
                length_um=sum(r['length_um'] for r in removed),
                cached_assigned_volume_um3=sum(r['cached_assigned_volume_um3'] for r in removed)),
        )
    return result


def density_checks(rows):
    x = np.array([r['branch_radius_length_weighted_mean_um'] for r in rows])
    weights = np.array([r['length_um'] for r in rows])
    checks = []
    for logarithmic in [False, True]:
        z = np.log(x) if logarithmic else x
        grid = np.linspace(z.min(), z.max(), 1200)
        for weight_name, w in [('equal_CC', None), ('centerline_length', weights)]:
            for factor in [.75, 1., 1.25]:
                kde = gaussian_kde(z, weights=w)
                kde.set_bandwidth(kde.factor * factor)
                density = kde(grid)
                peaks, _ = find_peaks(density, prominence=.05 * density.max())
                checks.append(dict(scale='log' if logarithmic else 'raw', weight=weight_name,
                    bandwidth_factor=factor, peak_count=len(peaks),
                    peak_radii_um=(np.exp(grid[peaks]) if logarithmic else grid[peaks]).tolist()))
    return checks


def split_overlap(a, b):
    a, b = np.asarray(a, dtype=bool), np.asarray(b, dtype=bool)
    intersection, union = int(np.sum(a & b)), int(np.sum(a | b))
    return dict(changed_components=int(np.sum(a != b)), thicker_intersection=intersection,
                thicker_union=union, thicker_jaccard=intersection/union)


def plots(rows, branch_rows, summary, distributions):
    radius = np.array([r['branch_radius_length_weighted_mean_um'] for r in rows])
    log_boundary = summary['splits']['log_branch_mean']['threshold_um']
    raw_boundary = summary['splits']['raw_branch_mean']['threshold_um']
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout='constrained')
    specs = [('score_Lr_um2', 'Size proxy Σ(branch length × median radius), µm²', True),
             ('length_um', 'Total CC centerline length (µm)', True),
             ('branches', 'Branches per CC', True),
             ('branch_radius_length_weighted_mean_um', 'Length-weighted mean branch radius (µm)', False)]
    for ax, (key, label, log) in zip(axes.flat, specs):
        values = np.array([r[key] for r in rows])
        if key == 'branches':
            bins = np.r_[.5, 1.5, 2.5, 3.5, 5.5, 8.5, 13.5, 21.5, 36.5]
        else:
            bins = np.geomspace(values.min(), values.max(), 27) if log else np.linspace(2, 16.5, 37)
        ax.hist(values, bins=bins, color=COLORS[0], edgecolor='white')
        if log:
            ax.set_xscale('log')
        if key == 'branch_radius_length_weighted_mean_um':
            ax.axvline(log_boundary, color=COLORS[1], ls='--', label=f'Log-radius k=2 boundary: {log_boundary:.2f}')
            ax.axvline(raw_boundary, color='#6453a3', ls=':', label=f'Raw-radius k=2 boundary: {raw_boundary:.2f}')
            ax.legend(fontsize=8)
        ax.set(xlabel=label, ylabel='Number of CCs')
        ax.grid(axis='y', alpha=.15)
        ax.spines[['top', 'right']].set_visible(False)
    fig.suptitle('Original category 4 before the upper-contact rule: 676 components, 1,716 branches\n'
                 'Component counts dominate the thinner end; diagnostic radius boundaries are not applied labels')
    save_figure(fig, 'component_distributions')

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.7), layout='constrained')
    xfields = [('length_um', 'CC length (µm)'), ('cached_assigned_volume_um3', 'Cached assigned CC volume (µm³)'),
               ('branches', 'Branches per CC')]
    for ax, (key, label) in zip(axes, xfields):
        for retained, color, name in [(False, '#8a9caa', 'Demoted by upper10'), (True, '#c66a24', 'Retained by upper10')]:
            rr = [r for r in rows if r['upper10_retained'] == retained and r[key] > 0]
            ax.scatter([r[key] for r in rr], [r['branch_radius_length_weighted_mean_um'] for r in rr],
                       color=color, s=23 if not retained else 43, alpha=.65, edgecolor='none', label=name)
        ax.set_xscale('log')
        ax.axhline(log_boundary, color=COLORS[1], ls='--', alpha=.5)
        ax.axhline(raw_boundary, color='#6453a3', ls=':', alpha=.5)
        ax.set(xlabel=label, ylabel='Length-weighted mean branch radius (µm)')
        ax.grid(alpha=.13)
        ax.spines[['top', 'right']].set_visible(False)
    axes[0].legend(fontsize=9)
    fig.suptitle('Thickness versus extent, volume and branching\n'
                 'Colors audit the old contact rule; all original category-4 components are included (zero assigned volumes omitted on log axis)')
    save_figure(fig, 'thickness_size_contact')

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), layout='constrained')
    samples = [(radius, np.ones(len(rows)), 'One vote per CC'),
               (radius, np.array([r['length_um'] for r in rows]), 'CC means weighted by total length'),
               (np.concatenate([v[0] for v in distributions.values()]),
                np.concatenate([v[1] for v in distributions.values()]), 'Local node radii weighted by arc length')]
    bins = np.linspace(0, 18, 73)
    for ax, (x, w, title) in zip(axes, samples):
        ax.hist(x, bins=bins, weights=w/w.sum()*100, color=COLORS[0], edgecolor='white')
        ax.axvline(log_boundary, color=COLORS[1], ls='--')
        ax.axvline(raw_boundary, color='#6453a3', ls=':')
        ax.set(xlabel='Radius (µm)', ylabel='Percent of respective total per bin', title=title)
        ax.grid(axis='y', alpha=.15)
        ax.spines[['top', 'right']].set_visible(False)
    fig.suptitle('Distinguishing many thin CCs from their share of the vessel centerline\n'
                 'The node-radius panel retains thickness variation within components')
    save_figure(fig, 'radius_weighting_and_internal_variation')

    fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout='constrained')
    for ax, retained in zip(axes, [False, True]):
        candidates = sorted([r for r in rows if r['upper10_retained'] == retained],
                            key=lambda r: -r['score_Lr_um2'])[:12]
        for i, row in enumerate(candidates):
            ax.plot([row['node_radius_arc_p10_um'], row['node_radius_arc_p90_um']], [i, i], color=COLORS[int(retained)], lw=3)
            ax.scatter(row['node_radius_arc_median_um'], i, color=COLORS[int(retained)], s=35)
            ax.scatter(row['branch_radius_length_weighted_mean_um'], i, color='black', marker='x', s=27)
        ax.set(yticks=range(len(candidates)), yticklabels=[f"CC {r['component_id']} ({r['branches']} branches)" for r in candidates],
               xlabel='Radius (µm)', title=f"Largest 12 by ΣLr: {'retained' if retained else 'demoted'} by upper10")
        ax.invert_yaxis()
        ax.grid(axis='x', alpha=.15)
        ax.axvline(log_boundary, color=COLORS[1], ls='--', alpha=.5)
        ax.spines[['top', 'right']].set_visible(False)
    fig.suptitle('Large components include thickness variation, whether or not they touch upper trunks\n'
                 'Line: node p10–p90; dot: node median; cross: length-weighted mean branch radius')
    save_figure(fig, 'large_components_radius_ranges')


def save_figure(fig, name):
    for ext in ['png', 'pdf']:
        fig.savefig(OUT / f'{name}.{ext}', dpi=180)
    plt.close(fig)


def main():
    start = time.perf_counter()
    OUT.mkdir(exist_ok=False)
    source = ROOT / 'cleaned_classification_volume_2026-11-08/branch_run'
    fitdir = ROOT / 'cleaned_classification_k2_k3_2026-11-07'
    context = ROOT / 'upper_context_postprocess_2026-11-08/upper10'
    paths = dict(graph=source/'graph.npz', branches=source/'branches.json', metrics=source/'metrics.json',
                 counts=source/'segmentation.json', config=source/'resolved-config.yaml',
                 graph_marker=source/'graph.stage.json', count_marker=source/'segment.stage.json',
                 fit=fitdir/'classification_fit.npz', fit_info=fitdir/'fit_results.json',
                 old_components=context/'penetrating_components.json', old_classes=context/'branch_classes.csv')
    hashes = {str(p): digest_file(p) for p in paths.values()}
    graph_marker = json.loads(paths['graph_marker'].read_text())
    for key in ['graph', 'branches', 'metrics']:
        assert hashes[str(paths[key])] == graph_marker['artifacts'][paths[key].name]
    assert hashes[str(paths['counts'])] == json.loads(paths['count_marker'].read_text())['artifacts']['segmentation.json']
    info = json.loads(paths['fit_info'].read_text())
    assert hashes[str(paths['fit'])] == info['frozen_sha256']
    for key in ['graph', 'branches']:
        expected = [v for k, v in info['input_sha256'].items() if k.endswith('/graph/'+paths[key].name)]
        assert expected == [hashes[str(paths[key])]]
    write_json(OUT/'plan.json', dict(input_sha256=hashes, category_id=4,
        scope='Original cleaned k2 orientation-based category 4 BEFORE upper-contact/depth postprocessing.',
        connectivity='Only original category-4 branches sharing junction endpoints; no bridging by other categories or across mask gaps.',
        size='Sum of arc length times branch median EDT radius, um^2; cached assigned voxel volume also reported.',
        thickness='Length-weighted branch median radii; unique-node arc-weighted mean and p10/median/p90.',
        split_diagnostics='k=2 on raw/log mean radius plus thickness-summary sensitivity; not new class labels or evidence by themselves of bimodality.',
        modality='Raw/log KDE; equal-CC/length weights; 0.75/1/1.25 times Scott bandwidth; peaks with prominence >=5% of max density.',
        dense_volume_read=False, labels_changed=False, topology_changed=False))
    graph = load_arrays(paths['graph'])
    branches = json.loads(paths['branches'].read_text())
    metrics = json.loads(paths['metrics'].read_text())
    prior = json.loads(paths['old_components'].read_text())
    counts = json.loads(paths['counts'].read_text())['voxel_counts']
    with np.load(paths['fit']) as fit:
        initial = fit['hierarchy_k2'].copy()
    with paths['old_classes'].open() as stream:
        old_class = {int(r['branch_id']): int(r['class_id']) for r in csv.DictReader(stream)}
    ids = (np.flatnonzero(initial == 4)+1).tolist()
    bg = nx.Graph()
    bg.add_nodes_from(ids)
    bg.add_edges_from((int(a), int(b)) for a, b in metrics['connectivity_edges'] if initial[a-1] == 4 and initial[b-1] == 4)
    components = sorted(nx.connected_components(bg), key=min)
    assert len(ids) == 1716 and len(components) == 676
    assert [sorted(c) for c in components] == [c['branch_ids'] for c in prior]
    endpoints = defaultdict(list)
    union = nx.utils.UnionFind(ids)
    for bid in ids:
        for node in [branches[bid-1]['nodes'][0], branches[bid-1]['nodes'][-1]]:
            endpoints[node].append(bid)
    for members in endpoints.values():
        union.union(*members)
    independent = defaultdict(list)
    for bid in ids:
        independent[union[bid]].append(bid)
    assert {frozenset(c) for c in components} == {frozenset(c) for c in independent.values()}
    spacing = np.array(yaml.safe_load(paths['config'].read_text())['input']['voxel_size_nm'])/1000
    voxel_volume = float(np.prod(spacing))
    xyz = graph['vertices'][:, ::-1]/1000 + OFFSET_XYZ_UM
    node_radius = graph['radius']/1000
    rows, branch_rows, distributions = [], [], {}
    length_errors, score_errors = [], []
    seen_nodes, seen_edges = set(), []
    for cid, group in enumerate(components, 1):
        bids = sorted(group)
        selected = [branches[bid-1] for bid in bids]
        edges = np.concatenate([np.column_stack([b['nodes'][:-1], b['nodes'][1:]]) for b in selected])
        nodes, inverse = np.unique(edges, return_inverse=True)
        assert not seen_nodes.intersection(nodes.tolist())
        seen_nodes.update(nodes.tolist())
        seen_edges.append(np.sort(edges, axis=1))
        ds = np.linalg.norm(xyz[edges[:, 1]]-xyz[edges[:, 0]], axis=1)
        weights = np.bincount(inverse, weights=np.repeat(ds/2, 2), minlength=len(nodes))
        br = np.array([b['median_radius_nm']/1000 for b in selected])
        bl = np.array([b['length_nm']/1000 for b in selected])
        length, score = float(bl.sum()), float(np.dot(bl, br))
        assert np.isclose(weights.sum(), length, atol=1e-8, rtol=1e-10)
        assert np.isclose(length, prior[cid-1]['total_length_um'], rtol=1e-12)
        assert np.isclose(score, prior[cid-1]['score_length_times_radius_um2'], rtol=1e-12)
        length_errors.append(abs(weights.sum()-length))
        score_errors.append(abs(score-prior[cid-1]['score_length_times_radius_um2']))
        nr = node_radius[nodes]
        q10, q50, q90 = quantiles(nr, weights, (.1, .5, .9))
        centroid = np.average(xyz[nodes], weights=weights, axis=0)
        anchor = nodes[np.argmin(np.linalg.norm(xyz[nodes]-centroid, axis=1))]
        volume_count = sum(int(counts.get(str(bid), 0)) for bid in bids)
        assert volume_count == prior[cid-1]['cached_voxels']
        retained = prior[cid-1]['retained']
        assert all(old_class[bid] == (4 if retained else 1) for bid in bids)
        row = dict(component_id=cid, branches=len(bids), nodes=len(nodes), length_um=length,
                   score_Lr_um2=score, cached_assigned_voxels=volume_count,
                   cached_assigned_volume_um3=volume_count*voxel_volume,
                   branch_radius_length_weighted_mean_um=score/length,
                   node_radius_arc_mean_um=float(np.average(nr, weights=weights)),
                   node_radius_arc_median_um=q50, node_radius_arc_p10_um=q10, node_radius_arc_p90_um=q90,
                   node_radius_p90_over_p10=q90/q10, upper10_retained=retained,
                   **{f'centroid_{a}_um': float(v) for a, v in zip('xyz', centroid)},
                   **{f'extent_{a}_um': float(v) for a, v in zip('xyz', np.ptp(xyz[nodes], axis=0))},
                   inspection_xyz_nm=';'.join(str(round(v*1000)) for v in xyz[anchor]),
                   branch_ids=';'.join(map(str, bids)))
        rows.append(row)
        distributions[cid] = (nr, weights)
        for bid, b, length_b, radius_b in zip(bids, selected, bl, br):
            branch_rows.append(dict(branch_id=bid, component_id=cid, length_um=float(length_b),
                median_radius_um=float(radius_b), cached_assigned_voxels=int(counts.get(str(bid), 0)),
                upper10_retained=retained))
    edge_array = np.concatenate(seen_edges)
    edge_keys = edge_array[:, 0].astype(np.int64)*len(xyz)+edge_array[:, 1]
    assert len(np.unique(edge_keys)) == len(edge_keys)
    assert sum(r['cached_assigned_voxels'] for r in rows) == 48232981
    for rank, row in enumerate(sorted(rows, key=lambda r: -r['score_Lr_um2']), 1):
        row['size_rank'] = rank
    split_results, splits = {}, {}
    for name, key, log in [
        ('raw_branch_mean', 'branch_radius_length_weighted_mean_um', False),
        ('log_branch_mean', 'branch_radius_length_weighted_mean_um', True),
        ('log_node_mean', 'node_radius_arc_mean_um', True),
        ('log_node_median', 'node_radius_arc_median_um', True)]:
        labels, result = radius_split(rows, key, log)
        splits[name] = labels
        result['groups'] = group_summary(rows, labels)
        split_results[name] = result
        for row, group in zip(rows, labels):
            row[f'diagnostic_{name}_group'] = 'thicker' if group else 'thinner'
    boundary = split_results['log_branch_mean']['threshold_um']
    for row in rows:
        nr, w = distributions[row['component_id']]
        row['arc_fraction_above_diagnostic_log_radius_boundary'] = float(w[nr > boundary].sum()/w.sum())
    fields = ['score_Lr_um2', 'cached_assigned_volume_um3', 'length_um', 'branches',
              'branch_radius_length_weighted_mean_um', 'node_radius_arc_mean_um', 'node_radius_arc_median_um',
              'node_radius_p90_over_p10']
    subsets = dict(all=rows, single_branch=[r for r in rows if r['branches'] == 1],
                   multiple_branches=[r for r in rows if r['branches'] > 1])
    descriptive = {name: {key: describe([r[key] for r in subset]) for key in fields} for name, subset in subsets.items()}
    radius = np.array([r['branch_radius_length_weighted_mean_um'] for r in rows])
    summary = dict(components=len(rows), branches=len(ids), singleton_components=len(subsets['single_branch']),
        total_length_um=sum(r['length_um'] for r in rows), total_score_Lr_um2=sum(r['score_Lr_um2'] for r in rows),
        voxel_volume_um3=voxel_volume, total_cached_volume_um3=sum(r['cached_assigned_volume_um3'] for r in rows),
        zero_assigned_volume_components=sum(r['cached_assigned_voxels'] == 0 for r in rows),
        upper10_retained=dict(components=sum(r['upper10_retained'] for r in rows),
            branches=sum(r['branches'] for r in rows if r['upper10_retained']),
            length_um=sum(r['length_um'] for r in rows if r['upper10_retained']),
            volume_um3=sum(r['cached_assigned_volume_um3'] for r in rows if r['upper10_retained'])),
        distributions=descriptive, splits=split_results,
        split_agreement={name: float(np.mean(splits[name] == splits['log_branch_mean'])) for name in splits if name != 'log_branch_mean'},
        split_overlap={name: split_overlap(splits[name], splits['log_branch_mean']) for name in splits if name != 'log_branch_mean'},
        mixed_CC_count_at_log_boundary=sum(.1 < r['arc_fraction_above_diagnostic_log_radius_boundary'] < .9 for r in rows),
        thickness_vs_size_spearman={key: float(spearmanr(radius, [r[key] for r in rows]).statistic)
                                    for key in ['length_um', 'branches', 'score_Lr_um2', 'cached_assigned_volume_um3']},
        size_proxy_vs_cached_volume_spearman=float(spearmanr([r['score_Lr_um2'] for r in rows], [r['cached_assigned_volume_um3'] for r in rows]).statistic),
        kde_checks=density_checks(rows),
        kde_by_branch_count={name: density_checks(subsets[name]) for name in ['single_branch', 'multiple_branches']},
        dense_volume_read=False, labels_changed=False, topology_changed=False)
    table(OUT/'components.csv', rows)
    table(OUT/'branches.csv', branch_rows)
    write_json(OUT/'components.json', rows)
    write_json(OUT/'summary.json', summary)
    print(json.dumps({k: v for k, v in summary.items() if k not in ['kde_checks', 'kde_by_branch_count', 'distributions', 'splits']}, indent=2), flush=True)
    plots(rows, branch_rows, summary, distributions)
    report(rows, summary)
    assert hashes == {str(p): digest_file(p) for p in paths.values()}
    write_json(OUT/'validation.json', dict(input_hashes_unchanged=True, original_category4_membership_exact=True,
        matches_prior_676_components=True, endpoint_and_branch_graph_components_agree=True,
        different_CCs_share_no_skeleton_nodes=True, selected_skeleton_edges_unique=len(edge_array),
        max_component_arc_length_error_um=max(length_errors), max_existing_size_score_error_um2=max(score_errors),
        cached_count_sum=48232981, spacing_zyx_um=spacing.tolist(), old_upper10_decisions_match=True,
        dense_volume_read=False, labels_changed=False, topology_changed=False))
    write_json(OUT/'status.json', dict(status='complete', seconds=time.perf_counter()-start))
    shutil.copy2(__file__, OUT/Path(__file__).name)
    write_json(OUT/'artifact_sha256.json', {p.name: digest_file(p) for p in OUT.iterdir()
                                        if p.is_file() and p.name != 'artifact_sha256.json'})


def report(rows, s):
    columns = [('score_Lr_um2', 'ΣLr size proxy (µm²)'), ('cached_assigned_volume_um3', 'Cached assigned volume (µm³)'),
               ('length_um', 'CC total length (µm)'), ('branches', 'Branches per CC'),
               ('branch_radius_length_weighted_mean_um', 'Length-weighted branch radius (µm)'),
               ('node_radius_arc_mean_um', 'Arc-weighted node radius (µm)')]
    distribution_rows = []
    for key, label in columns:
        d = s['distributions']['all'][key]
        distribution_rows.append(f"| {label} | {d['median']:,.2f} | {d['p10']:,.2f}–{d['p90']:,.2f} | {d['max']:,.2f} |")
    comparison = []
    for name in ['log_branch_mean', 'raw_branch_mean', 'log_node_mean', 'log_node_median']:
        fit = s['splits'][name]
        g = fit['groups']['thicker']
        comparison.append(f"| {name.replace('_', ' ')} | {fit['threshold_um']:.2f} | {g['cc_count']} | {g['branches']} | "
                          f"{100*g['length_um']/s['total_length_um']:.1f}% | {100*g['cached_assigned_volume_um3']/s['total_cached_volume_um3']:.1f}% | "
                          f"{g['removed_by_upper10']['cc_count']} |")
    examples = sorted([r for r in rows if not r['upper10_retained'] and r['diagnostic_log_branch_mean_group'] == 'thicker'],
                      key=lambda r: -r['score_Lr_um2'])[:8]
    example_rows = '\n'.join(f"| {r['component_id']} | {r['branches']} | {r['length_um']:.1f} | "
        f"{r['branch_radius_length_weighted_mean_um']:.2f} | {r['node_radius_arc_p10_um']:.2f}–{r['node_radius_arc_p90_um']:.2f} | "
        f"{r['inspection_xyz_nm'].replace(';', ', ')} |" for r in examples)
    g = s['splits']['log_branch_mean']['groups']
    group_measures = [
        ('CC count', lambda v: str(v['cc_count'])),
        ('Total branches', lambda v: str(v['branches'])),
        ('Median CC radius (µm)', lambda v: f"{v['radius']['median']:.2f}"),
        ('Median CC length (µm)', lambda v: f"{v['component_length']['median']:.1f}"),
        ('Median branches per CC', lambda v: f"{v['component_branches']['median']:.0f}"),
        ('Median ΣLr (µm²)', lambda v: f"{v['component_score_Lr']['median']:,.1f}"),
        ('Median assigned CC volume (µm³)', lambda v: f"{v['component_assigned_volume']['median']:,.0f}"),
        ('Share of assigned category-4 volume', lambda v: f"{100*v['cached_assigned_volume_um3']/s['total_cached_volume_um3']:.1f}%"),
    ]
    split_rows = '\n'.join(f"| {label} | {value(g['thinner'])} | {value(g['thicker'])} |" for label, value in group_measures)
    retained = s['upper10_retained']
    doc = f'''# Original category-4 component distributions — November 8, 2026

The user reports that the upper-contact cleanup removes plausible penetrating
vessels, including those separated from the upper trunk by another branch or a
mask gap. This diagnostic returns to the **original orientation-based category 4
after stud cleanup and before degree/contact postprocessing**. It does not alter
the accepted exports or apply a replacement classifier.

## Population and measurements

There are **{s['branches']:,} branches in {s['components']} connected components**,
including **{s['singleton_components']} single-branch CCs**. Connectivity uses only
original category-4 branches sharing junction endpoints. A branch of another
category or a mask gap still separates two CCs; the present audit cannot infer
biological continuity across such breaks.

The requested skeleton size measure is **Σ(branch arc length × branch median
node EDT radius)**, in µm². Component thickness is that score divided by total
length. We also compute unique-node radius summaries using half of each incident
selected edge's arc length as node weight, preserving local thickness variation.
All radii are cached measurements; no EDT is recomputed.

Actual **previously assigned volume** is available from cached branch voxel counts
times {s['voxel_volume_um3']:.8f} µm³ per voxel. It is the volume assigned to these
skeleton branches by the existing surface-Euclidean ownership method, not an
independent vessel segmentation or anatomical ground truth. We read its small
JSON table, not the mask/HDF5/precomputed volume. {s['zero_assigned_volume_components']}
CCs have zero assigned voxels and remain in all skeleton statistics; they are
omitted only from logarithmic volume scatter axes.

## Distribution of components

| Measurement | Median CC | 10th–90th percentile | Maximum |
|---|---:|---:|---:|
{chr(10).join(distribution_rows)}

Total category-4 centerline length is **{s['total_length_um']/1000:.2f} mm**;
cached assigned volume is **{s['total_cached_volume_um3']:,.0f} µm³**. ΣLr and cached
volume have Spearman correlation **{s['size_proxy_vs_cached_volume_spearman']:.3f}**.
The summary JSON also separates single-branch from multiple-branch components.

![Component distributions](component_distributions.png)

## Is there a thicker and thinner division?

There is a **large thin population plus a substantial thicker tail**. A two-way
relative partition is possible, but the distribution does not supply a unique,
stable gap separating two natural classes. Across equal-CC kernel-density curves,
both raw and log radius show one prominent peak at all three tested bandwidths.
Length weighting emphasizes the thicker structures; a second shoulder/peak can
appear with the narrowest log-radius smoothing, but is not stable to bandwidth.
These density checks are descriptive rather than a formal proof of unimodality.
Looking separately at single-branch and multiple-branch CCs also gives one
prominent equal-CC log-radius peak across the tested bandwidths.

The following KMeans partitions diagnose sensitivity; none becomes a vessel
label. KMeans with k=2 always makes two groups, even for a single skewed population.
Raw radius emphasizes the extreme thick tail, while log radius gives relative
thickness differences a more equal role. A high silhouette here does not establish
two biological populations. No position, upper contact, depth or anatomy label
enters these diagnostic partitions.

| Diagnostic radius split | Boundary (µm) | Thicker CCs | Their branches | Share of length | Share of assigned volume | Thicker CCs demoted by upper10 |
|---|---:|---:|---:|---:|---:|---:|
{chr(10).join(comparison)}

For the **log branch-radius** partition specifically:

| Measurement | Relatively thinner group | Relatively thicker group |
|---|---:|---:|
{split_rows}

This is one inspectable volume-relative split, not a proposed universal threshold
or a capillary/noncapillary anatomical boundary. The original capillary split also
influences which branches were eligible for category 4 in the first place.
The log-scale result is fairly stable across radius summaries: 77–82 thicker CCs,
with about 91% Jaccard overlap of thicker memberships when switching from the
branch summary to node mean or median. Raw-versus-log scaling matters much more.

Thickness alone also selects very short pieces: **{g['thicker']['components_shorter_than_mean_diameter']}
of the 80 thicker CCs** have total arc length smaller than twice their mean radius.
This flags short thick geometry for inspection; it does not by itself establish
an artifact or a biological vessel identity. Extent remains useful alongside
thickness when considering a replacement for mandatory upper contact.

![Thickness and component size](thickness_size_contact.png)

## Within-component variation and upper-contact losses

Of all original category-4 CCs, upper10 retained **{retained['components']}/{s['components']}**,
or **{retained['branches']}/{s['branches']} branches**, representing
**{100*retained['length_um']/s['total_length_um']:.1f}% of centerline length** and
**{100*retained['volume_um3']/s['total_cached_volume_um3']:.1f}% of assigned volume**.
Its requirement was direct contact of the category-4 CC with a retained upper CC.
Being one branch farther away, or lacking a mask connection, was sufficient to
lose support regardless of thickness. This audit does not establish the reason
for each particular missing connection.

Using the exploratory log-radius boundary as a diagnostic reference,
**{s['mixed_CC_count_at_log_boundary']} CCs** have more than 10% of their arc length
on each side of that radius. A CC-average label can therefore hide thinner and
thicker sections within one component. Radius-weighting changes the visual
prominence of vessels; a count histogram should not be mistaken for the amount
of tissue occupied by each thickness group.

![Radius weighting and local variation](radius_weighting_and_internal_variation.png)

![Thickness ranges in substantial components](large_components_radius_ranges.png)

These are the largest eight demoted components by ΣLr that lie in the exploratory
log-radius thicker group. The coordinates are actual skeleton nodes near each
component's centerline centroid, in global XYZ nanometers. IDs retain the original
penetrating-component numbering; **they are not size ranks**.

| Category-4 CC | Branches | Length (µm) | Mean branch radius (µm) | Node radius p10–p90 (µm) | Inspection XYZ (nm) |
|---|---:|---:|---:|---:|---|
{example_rows}

Thickness and extent are useful diagnostics independent of upper contact. They
can supply evidence for preserving disconnected substantial candidates, but this
analysis alone does not validate a cutoff or show that every thick candidate is
a penetrating vessel. There is no new pruning, gap bridging, reclassification or
dense-volume generation in this experiment.

## Artifacts and validation

- [Component measurements and diagnostic groups](components.csv)
- [Branch membership and measurements](branches.csv)
- [Statistics, split sensitivity and density checks](summary.json)
- [Input provenance and analysis plan](plan.json)
- [Checks](validation.json)
- [Reproducible analysis source](analyze_penetrating_components.py)

CC membership reproduces all 676 preexisting components and independently agrees
with an endpoint-union calculation. Selected skeleton edges are unique; distinct
CCs share no selected node. Arc lengths, ΣLr and cached voxel counts reproduce
previous records; all source hashes remain unchanged. Descriptive statistics
refer to this selected population in one volume, not independent biological
replicates or classification accuracy.
'''
    (OUT/'README.md').write_text(doc)
    import markdown
    (OUT/'README.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        '<title>Original category-4 component distributions</title><style>'
        'body{font:16px/1.6 system-ui;max-width:1200px;margin:35px auto;padding:0 24px;color:#263238}'
        'img{max-width:100%}table{border-collapse:collapse}td,th{padding:6px 10px;border-bottom:1px solid #ccd5d8}'
        'a{color:#176396}code{background:#edf1f3;padding:2px 4px}</style><body>'
        + markdown.markdown(doc, extensions=['tables', 'fenced_code']) + '</body></html>')


if __name__ == '__main__':
    main()
