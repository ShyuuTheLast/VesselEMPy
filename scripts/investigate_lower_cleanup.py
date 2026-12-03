"""Investigate lower-CC dust then position rules without changing vessel labels."""
from VesselEMPy.research_paths import research_path
import csv
import json
from pathlib import Path
import shutil
import time

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score

from VesselEMPy.io import digest_file, load_arrays, write_json

ROOT = research_path('analysis')
OUT = ROOT/'lower_cleanup_investigation_2026-11-08'
COLORS = {3: '#9d68bc', 4: '#35a78d', 5: '#9ba9ae'}
NAMES = {3: 'bottom thick candidate', 4: 'enter penetrating candidate pool', 5: 'dust candidate: enter residual pool'}


def read_table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def table(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def size_fit(score, k, logarithmic):
    x = np.log(score) if logarithmic else score
    fit = KMeans(n_clusters=k, n_init=30, random_state=0).fit(x[:, None])
    order = np.argsort(fit.cluster_centers_[:, 0])
    centers = fit.cluster_centers_[order, 0]
    boundaries = (centers[:-1]+centers[1:])/2
    labels = np.searchsorted(boundaries, x)
    assert np.array_equal(labels, np.argsort(order)[fit.labels_])
    return labels, dict(k=k, scale='natural log' if logarithmic else 'raw',
        centers_score_um2=(np.exp(centers) if logarithmic else centers).tolist(),
        boundaries_score_um2=(np.exp(boundaries) if logarithmic else boundaries).tolist(),
        silhouette=float(silhouette_score(x[:, None], labels)))


def position_fit(y, keep, weights):
    fit = KMeans(n_clusters=2, n_init=30, random_state=0).fit(
        y[keep, None], sample_weight=None if weights is None else weights[keep])
    centers = np.sort(fit.cluster_centers_[:, 0])
    boundary = float(centers.mean())
    categories = np.where(~keep, 5, np.where(y > boundary, 3, 4))
    return categories, dict(centers_y_um=centers.tolist(), boundary_y_um=boundary)


def population(rows, categories):
    result = {}
    totals = {key: sum(r[key] for r in rows) for key in ['score_Lr_um2', 'length_um', 'cached_assigned_voxels']}
    for category in [5, 4, 3]:
        selected = [r for r, c in zip(rows, categories) if c == category]
        result[str(category)] = dict(name=NAMES[category], cc_count=len(selected),
            component_ids=[r['component_id'] for r in selected],
            branch_count=sum(r['branches'] for r in selected),
            **{key: sum(r[key] for r in selected) for key in totals},
            **{key+'_fraction': sum(r[key] for r in selected)/total for key, total in totals.items()},
            length_range_um=[min(r['length_um'] for r in selected), max(r['length_um'] for r in selected)],
            y_centroid_range_um=[min(r['centroid_y_um'] for r in selected), max(r['centroid_y_um'] for r in selected)])
    return result


def main():
    start = time.perf_counter()
    OUT.mkdir(exist_ok=False)
    lower = ROOT/'lower_transverse_components_2026-11-08'
    source = ROOT/'cleaned_classification_volume_2026-11-08/branch_run'
    accepted = ROOT/'cc_morphology_context_2026-11-08/classification'
    paths = dict(cc=lower/'components.json', cc_graph=lower/'lower_components.npz',
        branch_table=lower/'branch_components.csv', positions=ROOT/'lower_Lr_position_2026-11-08/components.csv',
        accepted_classes=accepted/'branch_classes.csv', accepted_summary=accepted/'summary.json',
        voxel_counts=source/'segmentation.json', count_marker=source/'segment.stage.json')
    hashes = {str(p): digest_file(p) for p in paths.values()}
    assert hashes[str(paths['voxel_counts'])] == json.loads(paths['count_marker'].read_text())['artifacts']['segmentation.json']
    write_json(OUT/'plan.json', dict(input_sha256=hashes,
        scope='Investigate original 54 lower CCs (151 branches) before any new label update.',
        dust='Primary exploratory split: k2 on log(sum branch length * median node EDT radius). Compare raw k2 and log k3.',
        position='k2 on arc-length centroid Y among size survivors; compare equal-CC, Lr-weighted and length-weighted fits.',
        primary_proposal='log-size k2 survivors, followed by Lr-weighted Y k2; larger Y group is bottom.',
        sensitivity='Remove each CC once, refit both stages, and evaluate all original CCs. Descriptive perturbation, not independent validation.',
        next_stage='Nonbottom survivors would join original penetrating candidates BEFORE rebuilding CCs/refitting thickness. Not performed here.',
        scope_limits='No accepted label changes, full classifier refit, skeleton merge, anatomical-label input, dense mask access or volume projection.'))
    components = json.loads(paths['cc'].read_text())
    previous = {int(r['component_id']): r for r in read_table(paths['positions'])}
    branch_rows = read_table(paths['branch_table'])
    classes = {int(r['branch_id']): int(r['class_id']) for r in read_table(paths['accepted_classes'])}
    voxel_counts = json.loads(paths['voxel_counts'].read_text())['voxel_counts']
    assert len(components) == 54 and len(branch_rows) == 151
    assert len({int(r['branch_id']) for r in branch_rows}) == 151
    assert {int(r['branch_id']) for r in branch_rows} == {bid for bid, c in classes.items() if c == 3}
    rows = []
    for cc in components:
        cid = cc['component_id']
        b = [r for r in branch_rows if int(r['component_id']) == cid]
        assert sorted(int(r['branch_id']) for r in b) == cc['branch_ids']
        length = sum(float(r['length_um']) for r in b)
        score = sum(float(r['length_um'])*float(r['radius_median_um']) for r in b)
        voxels = sum(voxel_counts.get(str(r['branch_id']), 0) for r in b)
        assert np.isclose(length, cc['total_length_um'], rtol=1e-12)
        assert np.isclose(score, cc['score_length_times_radius_um2'], rtol=1e-12)
        assert voxels == cc['cached_assigned_voxels']
        p = previous[cid]
        assert np.isclose(score, float(p['score_Lr_um2']), rtol=1e-12)
        rows.append(dict(component_id=cid, branches=len(b), length_um=length, score_Lr_um2=score,
            branch_radius_length_weighted_mean_um=score/length,
            cached_assigned_voxels=voxels, cached_assigned_volume_um3=voxels*.08388608,
            **{f'centroid_{a}_um': float(p[f'centroid_{a}_um']) for a in 'xyz'},
            y_min_um=cc['bounds_global_xyz_nm'][0][1]/1000, y_max_um=cc['bounds_global_xyz_nm'][1][1]/1000,
            inspection_xyz_nm=';'.join(str(round(v)) for v in cc['inspection_node_global_xyz_nm']),
            branch_ids=';'.join(map(str, cc['branch_ids']))))
    assert sum(r['cached_assigned_voxels'] for r in rows) == 10865169
    graph = load_arrays(paths['cc_graph'])
    xyz = graph['vertices'][:, ::-1]/1000+[282.112, 245.760, 316.160]
    edges = graph['edges']
    edge_cc = graph['component_id'][edges[:, 0]]
    assert np.array_equal(edge_cc, graph['component_id'][edges[:, 1]])
    lengths = np.linalg.norm(xyz[edges[:, 0]]-xyz[edges[:, 1]], axis=1)
    mid = (xyz[edges[:, 0]]+xyz[edges[:, 1]])/2
    max_length_error, max_centroid_error = 0., 0.
    for r in rows:
        use = edge_cc == r['component_id']
        centroid = np.average(mid[use], weights=lengths[use], axis=0)
        error = np.max(np.abs(centroid-[r[f'centroid_{a}_um'] for a in 'xyz']))
        length_error = abs(lengths[use].sum()-r['length_um'])
        assert error < 1e-8 and length_error < 1e-8
        max_length_error = max(max_length_error, length_error)
        max_centroid_error = max(max_centroid_error, error)
    score = np.array([r['score_Lr_um2'] for r in rows])
    y = np.array([r['centroid_y_um'] for r in rows])
    length = np.array([r['length_um'] for r in rows])
    size_results, size_labels = {}, {}
    for name, k, log in [('raw2', 2, False), ('log2', 2, True), ('log3', 3, True)]:
        labels, result = size_fit(score, k, log)
        result['groups'] = [dict(group=g, component_ids=[r['component_id'] for r, c in zip(rows, labels) if c == g],
            cc_count=int(np.sum(labels == g)), branch_count=sum(r['branches'] for r, c in zip(rows, labels) if c == g))
            for g in range(k)]
        size_results[name], size_labels[name] = result, labels
    keep_sets = dict(log2_survivors=size_labels['log2'] == 1,
                     log3_non_tiny=size_labels['log3'] > 0,
                     log3_largest_only=size_labels['log3'] == 2)
    proposals, assignments = {}, {}
    for name, keep in keep_sets.items():
        for weight_name, weights in [('equal_CC', None), ('Lr', score), ('length', length)]:
            key = name+'__'+weight_name
            labels, fit = position_fit(y, keep, weights)
            assignments[key] = labels
            proposals[key] = dict(size_selection=name, position_weight=weight_name, **fit,
                                  populations=population(rows, labels))
    primary_key = 'log2_survivors__Lr'
    primary = assignments[primary_key]
    cutoff = size_results['log2']['boundaries_score_um2'][0]
    y_boundary = proposals[primary_key]['boundary_y_um']
    sensitivity = []
    loo_labels = []
    for omitted in range(len(rows)):
        train = np.arange(len(rows)) != omitted
        _, size = size_fit(score[train], 2, True)
        boundary = size['boundaries_score_um2'][0]
        keep = train & (score > boundary)
        _, position = position_fit(y, keep, score)
        category = np.where(score <= boundary, 5, np.where(y > position['boundary_y_um'], 3, 4))
        loo_labels.append(category)
        sensitivity.append(dict(omitted_component_id=omitted+1, size_boundary_um2=boundary,
            y_boundary_um=position['boundary_y_um'], changed_components=int(np.sum(category != primary)),
            changed_component_ids=';'.join(str(i+1) for i in np.flatnonzero(category != primary))))
    loo = np.asarray(loo_labels)
    assert np.all(loo[:, :5] == primary[None, :5])
    for i, r in enumerate(rows):
        r['proposed_stage_class'] = int(primary[i])
        r['proposed_role'] = NAMES[int(primary[i])]
        r['log_size_tier_k3'] = int(size_labels['log3'][i])
        r['crosses_primary_y_boundary'] = bool(r['y_min_um'] <= y_boundary <= r['y_max_um'])
        r['leave_one_out_same_proposal_fraction'] = float(np.mean(loo[:, i] == primary[i]))
        for c in [3, 4, 5]:
            r[f'leave_one_out_class_{c}_count'] = int(np.sum(loo[:, i] == c))
    proposed_branches = []
    for r in rows:
        for bid in map(int, r['branch_ids'].split(';')):
            proposed_branches.append(dict(branch_id=bid, original_lower_component_id=r['component_id'],
                accepted_class_id=3, proposed_stage_class=r['proposed_stage_class'], proposed_role=r['proposed_role']))
    assert len(proposed_branches) == len({r['branch_id'] for r in proposed_branches}) == 151
    assert all(r['accepted_class_id'] == classes[r['branch_id']] for r in proposed_branches)
    summary = dict(primary_key=primary_key, primary=proposals[primary_key],
        dust_boundary_Lr_um2=cutoff, size_fits=size_results,
        all_cc_count=54, all_branch_count=151,
        all_score_Lr_um2=float(score.sum()), all_length_um=float(length.sum()),
        all_cached_voxels=sum(r['cached_assigned_voxels'] for r in rows),
        primary_bottom_ids=proposals[primary_key]['populations']['3']['component_ids'],
        equal_CC_position_extra_bottom_ids=[i+1 for i in range(54) if assignments['log2_survivors__equal_CC'][i] == 3 and primary[i] != 3],
        size_and_length_position_same_membership=bool(np.array_equal(primary, assignments['log2_survivors__length'])),
        leave_one_out_size_boundary_range_um2=[min(r['size_boundary_um2'] for r in sensitivity), max(r['size_boundary_um2'] for r in sensitivity)],
        leave_one_out_y_boundary_range_um=[min(r['y_boundary_um'] for r in sensitivity), max(r['y_boundary_um'] for r in sensitivity)],
        variable_component_ids=[r['component_id'] for r in rows if r['leave_one_out_same_proposal_fraction'] < 1],
        original_labels_changed=False, geometry_changed=False, penetrating_classifier_rerun=False,
        volume_read=False, volume_projected=False)
    table(OUT/'components.csv', rows)
    write_json(OUT/'components.json', rows)
    table(OUT/'proposed_lower_branch_roles.csv', proposed_branches)
    table(OUT/'leave_one_out.csv', sensitivity)
    table(OUT/'inspection_points.csv', [r for r in rows if r['component_id'] in [1, 2, 3, 4, 5, 6, 10, 13, 28, 34, 35, 37, 38, 39]])
    write_json(OUT/'summary.json', summary)
    write_json(OUT/'proposals.json', proposals)
    plots(rows, size_labels, summary, proposals, xyz, edges, edge_cc)
    report(rows, summary, proposals)
    assert hashes == {str(p): digest_file(p) for p in paths.values()}
    write_json(OUT/'validation.json', dict(input_hashes_unchanged=True, accepted_lower_membership_exact=True,
        unique_complete_lower_branch_coverage=151, component_count=54,
        scores_reconstructed_from_branch_lengths_and_radii=True, cached_voxel_total=10865169,
        cc_geometry_centroids_match_saved_summaries=True, max_centroid_difference_um=float(max_centroid_error),
        max_length_difference_um=float(max_length_error), accepted_labels_unchanged=True,
        no_dense_volume_read=True, no_classifier_or_geometry_change=True))
    write_json(OUT/'status.json', dict(status='complete', seconds=time.perf_counter()-start))
    shutil.copy2(__file__, OUT/Path(__file__).name)
    write_json(OUT/'artifact_sha256.json', {p.name: digest_file(p) for p in OUT.iterdir() if p.is_file() and p.name != 'artifact_sha256.json'})
    print(json.dumps({k: v for k, v in summary.items() if k != 'size_fits'}, indent=2), flush=True)


def save(fig, name):
    for ext in ['png', 'pdf']:
        fig.savefig(OUT/f'{name}.{ext}', dpi=180)
    plt.close(fig)


def plots(rows, size_labels, s, proposals, xyz, edges, edge_cc):
    score = np.array([r['score_Lr_um2'] for r in rows])
    tier_colors = np.array(['#ccd5dc', '#7296ad', '#25516f'])
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), layout='constrained')
    axes[0].bar(np.arange(1, 55), score, color=tier_colors[size_labels['log3']], width=.9)
    axes[0].set(yscale='log', xlabel='Lower CC ID (ranked by ΣLr)', ylabel='ΣLr size proxy (µm²)',
                title='Five dominant CCs, medium fragments and tiny fragments')
    axes[0].axhline(s['dust_boundary_Lr_um2'], color='#333', ls='--', label=f"Log k=2 boundary: {s['dust_boundary_Lr_um2']:.1f}")
    for boundary in s['size_fits']['log3']['boundaries_score_um2']:
        axes[0].axhline(boundary, color='#98558b', ls=':', alpha=.7)
    axes[0].legend(handles=[Line2D([0], [0], color=color, lw=6, label=label)
        for color, label in zip(tier_colors, ['Log k=3: tiny', 'Log k=3: medium', 'Log k=3: dominant'])]
        + [Line2D([0], [0], color='#333', ls='--', label=f"Log k=2 boundary: {s['dust_boundary_Lr_um2']:.1f}")], fontsize=8)
    for r in rows:
        c = r['proposed_stage_class']
        axes[1].vlines(r['score_Lr_um2'], r['y_min_um'], r['y_max_um'], color=COLORS[c], alpha=.6, lw=1)
        axes[1].scatter(r['score_Lr_um2'], r['centroid_y_um'], color=COLORS[c], s=35 if r['component_id'] > 5 else 70, zorder=3)
        if r['component_id'] in [1, 2, 3, 4, 5, 6, 10, 13, 34, 35, 39]:
            axes[1].annotate(str(r['component_id']), (r['score_Lr_um2'], r['centroid_y_um']),
                             xytext=(4, -7 if r['component_id'] == 35 else 5), textcoords='offset points', fontsize=8)
    axes[1].axvline(s['dust_boundary_Lr_um2'], color='#333', ls='--')
    axes[1].axhline(s['primary']['boundary_y_um'], color='#98558b', ls='--', label=f"Size-weighted Y split: {s['primary']['boundary_y_um']:.1f} µm")
    axes[1].axhline(proposals['log2_survivors__equal_CC']['boundary_y_um'], color='#986c31', ls=':',
                    label=f"Equal-CC Y split: {proposals['log2_survivors__equal_CC']['boundary_y_um']:.1f} µm")
    axes[1].set(xscale='log', xlabel='ΣLr size proxy (µm²)', ylabel='Global centroid Y (µm)',
                title='Proposed dust filter then bottom-layer split')
    axes[1].invert_yaxis()
    axes[1].legend(fontsize=8, loc='upper left')
    for ax in axes:
        ax.grid(alpha=.13)
        ax.spines[['top', 'right']].set_visible(False)
    fig.suptitle('Lower-thick investigation: saved skeleton measurements only; no labels changed\n'
                 'Right-panel vertical bars show each CC’s full Y extent')
    save(fig, 'lower_size_and_position')

    fig, axes = plt.subplots(1, 2, figsize=(12, 6), layout='constrained')
    for ax, horizontal, label in zip(axes, [0, 2], ['X', 'Z']):
        for c in [5, 4, 3]:
            ids = [r['component_id'] for r in rows if r['proposed_stage_class'] == c]
            selected = np.isin(edge_cc, ids)
            ax.add_collection(LineCollection(xyz[edges[selected]][:, :, [horizontal, 1]], colors=COLORS[c], lw=1.4 if c != 5 else 1.0))
        for r in rows:
            if r['component_id'] in [1, 2, 3, 4, 5, 6, 10, 13, 34, 35, 39]:
                ax.annotate(str(r['component_id']), (r[f'centroid_{label.lower()}_um'], r['centroid_y_um']),
                            xytext=(3, 4), textcoords='offset points', fontsize=8)
        ax.axhline(s['primary']['boundary_y_um'], color='#777', ls='--', lw=.8)
        ax.autoscale()
        ax.invert_yaxis()
        ax.set_aspect('equal')
        ax.set(xlabel=f'Global {label} (µm)', ylabel='Global Y (µm)')
    fig.suptitle('Proposed roles of the original lower-category components\n'
                 'Purple: bottom; green: enter penetrating pool; gray: enter residual pool')
    save(fig, 'lower_proposed_roles_spatial')


def report(rows, s, proposals):
    groups = s['primary']['populations']
    main_rows = '\n'.join(f"| {NAMES[c]} | {groups[str(c)]['cc_count']} | {groups[str(c)]['branch_count']} | "
        f"{100*groups[str(c)]['score_Lr_um2_fraction']:.1f}% | {100*groups[str(c)]['cached_assigned_voxels_fraction']:.1f}% |" for c in [5, 4, 3])
    choices = []
    for key in ['log2_survivors__Lr', 'log2_survivors__length', 'log2_survivors__equal_CC',
                'log3_non_tiny__Lr', 'log3_largest_only__Lr']:
        p = proposals[key]
        choices.append(f"| {key.replace('__', ' / ').replace('_', ' ')} | {p['populations']['5']['cc_count']} | "
            f"{p['populations']['4']['cc_count']} | {p['populations']['3']['cc_count']} | {p['boundary_y_um']:.1f} |")
    example_rows = '\n'.join(f"| {r['component_id']} | {r['score_Lr_um2']:.1f} | {r['length_um']:.1f} | {r['centroid_y_um']:.1f} | "
        f"{r['proposed_role']} | {r['inspection_xyz_nm'].replace(';', ', ')} |" for r in rows
        if r['component_id'] in [6, 10, 13, 34, 35, 37, 38, 39])
    bottom_ids = ', '.join(map(str, s['primary_bottom_ids']))
    doc = f'''# Lower-thick cleanup investigation — November 8, 2026

The latest CC morphology/connector skeleton and volume were visually accepted.
The next requested investigation is lower cleanup: remove dust by component size,
separate surviving CCs by position, route substantial nonbottom components into
the penetrating candidate pool, and later allow lower vessels to anchor transitions.
**This report tests the first two steps only. No accepted labels or volumes change.**

## What the measurements support

The 54 lower CCs contain 151 branches. Their ΣLr sizes form a heavy-tailed
distribution: five dominant components, a middle group, and tiny fragments.
There is no unique empty gap establishing biological dust. Raw-size k2 isolates
only CC 1 because its score is much larger than the rest; its high silhouette
does not make the other 53 CCs dust.

An exploratory **k2 split on log ΣLr** gives a boundary of
**{s['dust_boundary_Lr_um2']:.2f} µm²**. The 18 smaller CCs are IDs37–54, all
single branches, with total lengths of 0.51–23.73 µm per component. They carry only
**{100*groups['5']['score_Lr_um2_fraction']:.2f}% of the lower ΣLr score** and
**{100*groups['5']['cached_assigned_voxels_fraction']:.2f}% of its cached assigned
volume**. This is a modest dust-removal candidate, not a proof that those structures
are segmentation artifacts. Their geometry would remain in the skeleton.

Log-size k3 produces tiny/medium/large groups of 15, 34 and 5 CCs, with boundaries
{s['size_fits']['log3']['boundaries_score_um2'][0]:.2f} and
{s['size_fits']['log3']['boundaries_score_um2'][1]:.2f} µm². Keeping only the five
largest would send 49 CCs to the residual pool, including components 100–140 µm long.
It would discard 22.5% of currently assigned lower volume before contextual
reassignment. That is a considerably more aggressive interpretation of “dust.”

## Position of size survivors

For the 36 log-k2 size survivors, k2 clustering of Y **weighted by each CC’s ΣLr**
finds centers **{s['primary']['centers_y_um'][0]:.1f} and
{s['primary']['centers_y_um'][1]:.1f} µm**, and boundary
**{s['primary']['boundary_y_um']:.1f} µm**. Larger Y is toward the bottom.
Weighting gives substantial structures more influence on the layer location;
each CC’s coordinate itself is an arc-length centroid without radius weights.

Weighting by length alone produces the same bottom membership and a boundary of
{proposals['log2_survivors__length']['boundary_y_um']:.1f} µm. In contrast, giving
every CC one equal vote pulls the boundary to
{proposals['log2_survivors__equal_CC']['boundary_y_um']:.1f} µm and additionally calls
CCs 10, 19, 22, 28 and 36 bottom. Thus numerous smaller middle pieces affect the positional
fit if their influence is equal to that of the large bottom structures.

The proposed bottom CCs are **{bottom_ids}**. Their centroids span 977.7–1104.8 µm.
The large middle CCs 2 and 5 enter the proposed penetrating pool, consistent with
the requested geometric rule. Their anatomical identity is not inferred from
these measurements alone.

| Proposed stage role | CCs | Branches | Share of lower ΣLr | Share of assigned lower volume |
|---|---:|---:|---:|---:|
{main_rows}

These stage roles are not final vessel labels. Residual candidates would later
become transition or capillary under the contextual rule. Nonbottom survivors
would enter the penetrating pool **before CC reconstruction and thickness
clustering**, so this table does not imply that all 79 branches will survive as
penetrating. That downstream refit is intentionally not performed in this probe.

![Component size and Y distribution](lower_size_and_position.png)

![Spatial proposal on unchanged lower skeletons](lower_proposed_roles_spatial.png)

## Alternative choices and boundary sensitivity

| Size-survivor selection / Y weighting | Dust CCs | Nonbottom CCs | Bottom CCs | Y boundary (µm) |
|---|---:|---:|---:|---:|
{chr(10).join(choices)}

Removing each CC once and refitting the two stages gives a size boundary range
**{s['leave_one_out_size_boundary_range_um2'][0]:.1f}–{s['leave_one_out_size_boundary_range_um2'][1]:.1f} µm²**
and Y boundary range **{s['leave_one_out_y_boundary_range_um'][0]:.1f}–{s['leave_one_out_y_boundary_range_um'][1]:.1f} µm**.
All 54 original CCs are evaluated against every refit, including the omitted one.
This is a sensitivity check, not a confidence interval or independent validation.
The five dominant components keep their proposed roles throughout. Most changes
occur among small CCs near the size boundary; CC 10 is the main positional case.

CC 10 spans Y 920.6–949.0 µm and has centroid 934.8 µm, close to the full-data weighted
boundary. CC 39 is a small 17.2 µm component already near the bottom: the log-k2 dust
filter removes it, while the log-k3 tiny-fragment filter keeps it. These are useful
inspection cases before selecting a production rule. All 54 perturbation results
and per-CC decision frequencies are saved.

| CC | ΣLr (µm²) | Length (µm) | Y centroid (µm) | Primary proposed role | Inspection XYZ (nm) |
|---|---:|---:|---:|---|---|
{example_rows}

## Definitions, scope and files

ΣLr is the sum of branch arc length times cached branch median node EDT radius,
in µm². It is a size proxy, not a physical volume. Cached assigned voxel counts
provide volume fractions without opening the dense mask. Strict original lower
CC membership is unchanged; components are never joined across other labels or
mask gaps. Position uses the previously verified arc-length centroid, and full
Y bounds are recorded. No How annotation labels enter either fit.

The current accepted upper and penetrating classes remain untouched. A later
implementation would keep upper10, apply the selected lower proposal, refit the
penetrating pool, retain the existing upper–penetrating individual-connector rule,
then add surviving lower thick vessels as transition anchors. Junction merging
remains a separate subsequent task; none has been applied.

- [All 54 component measurements and diagnostic roles](components.csv)
- [All 151 proposed lower branch roles](proposed_lower_branch_roles.csv)
- [Nine size/position proposals](proposals.json)
- [Summary and fitted boundaries](summary.json)
- [Leave-one-component-out sensitivity](leave_one_out.csv)
- [Inspection coordinates](inspection_points.csv)
- [Validation](validation.json)
- [Provenance and plan](plan.json)
- [Reproducible source](investigate_lower_cleanup.py)

All inputs are hash-checked unchanged. Branch lengths/radii independently
reconstruct the size score; cached counts sum to 10,865,169 lower voxels. The small
saved lower-skeleton graph independently reproduces CC lengths and centroids.
Its 151 branches exactly match class 3 in the newly accepted full classification.
No classification, skeleton geometry, radius or volume file is modified.
'''
    (OUT/'README.md').write_text(doc)
    import markdown
    (OUT/'README.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        '<title>Lower-thick cleanup investigation</title><style>'
        'body{font:16px/1.6 system-ui;max-width:1200px;margin:35px auto;padding:0 24px;color:#263238}'
        'img{max-width:100%}table{border-collapse:collapse}td,th{padding:6px 10px;border-bottom:1px solid #ccd5d8}'
        'a{color:#176396}</style><body>'+markdown.markdown(doc, extensions=['tables'])+'</body></html>')


if __name__ == '__main__':
    main()
