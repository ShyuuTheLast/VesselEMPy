"""Apply accepted lower size/position cleanup, refit penetrating CCs, and export.

Fast production run: no standalone tests, independent skeleton readback, exhaustive
voxel readback or full artifact-hash sweep. The existing exporter's source/write
checks remain enabled. Original geometry and ownership are reused.
"""
from VesselEMPy.research_paths import research_path
import argparse
import csv
import json
from pathlib import Path
import shutil
import time

import networkx as nx
import numpy as np
from sklearn.cluster import KMeans

from VesselEMPy.profiling import measured
from VesselEMPy.attributes import attach_attribute, export_skeletons
from VesselEMPy.class_projection import project_class_variants
from VesselEMPy.context_postprocessing import morphology_context_labels
from VesselEMPy.io import load_arrays, save_arrays, write_json

ROOT = research_path('analysis')
SOURCE = ROOT/'cleaned_classification_volume_2026-11-08/branch_run'
FIT = ROOT/'cleaned_classification_k2_k3_2026-11-07/classification_fit.npz'
BASELINE = ROOT/'cc_morphology_context_2026-11-08/classification'
LOWER = ROOT/'lower_cleanup_investigation_2026-11-08'
ATTRIBUTE = 'lower_cleanup_class'
EXPECTED = 'da186f634be70450d8496cb9c03cf0ee3bd3a9304256972d2694652d4891c545'
OFFSET = np.array([282112., 245760., 316160.])
NAMES = {1: 'capillary_like', 2: 'upper_thick_transverse_candidate',
         3: 'lower_thick_transverse_candidate', 4: 'penetrating_noncapillary_candidate',
         5: 'other_noncapillary_candidate', 6: 'transition_candidate'}
COLORS = {1: '#9ba9ae', 2: '#e29b36', 3: '#9d68bc', 4: '#35a78d', 5: '#577dbe', 6: '#237fbd'}


def read_table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def table(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def counts(labels):
    return {str(k): int(np.sum(labels == k)) for k in NAMES}


def classify(out):
    start = time.perf_counter()
    folder = out/'classification'
    folder.mkdir()
    graph = load_arrays(SOURCE/'graph.npz')
    branches = json.loads((SOURCE/'branches.json').read_text())
    metrics = json.loads((SOURCE/'metrics.json').read_text())
    with np.load(FIT) as fit:
        original = fit['hierarchy_k2'].copy()
    previous_table = read_table(BASELINE/'branch_classes.csv')
    previous = np.zeros(len(original), np.uint32)
    for r in previous_table:
        previous[int(r['branch_id'])-1] = int(r['class_id'])
    upper = (np.flatnonzero(previous == 2)+1).tolist()
    lower_rows = json.loads((LOWER/'components.json').read_text())
    lower_summary = json.loads((LOWER/'summary.json').read_text())
    staged = original.copy()
    lower_cc = np.zeros(len(original), np.uint32)
    for r in lower_rows:
        ids = np.array(list(map(int, r['branch_ids'].split(';'))))
        staged[ids-1] = r['proposed_stage_class']
        lower_cc[ids-1] = r['component_id']
    endpoints = np.asarray([[b['nodes'][0], b['nodes'][-1]] for b in branches], np.int64)
    length = np.array([b['length_nm']/1000 for b in branches])
    radius = np.array([b['median_radius_nm']/1000 for b in branches])
    candidate_ids = (np.flatnonzero(staged == 4)+1).tolist()
    bg = nx.Graph()
    bg.add_nodes_from(candidate_ids)
    bg.add_edges_from((a, b) for a, b in metrics['connectivity_edges'] if staged[a-1] == 4 and staged[b-1] == 4)
    components = sorted(nx.connected_components(bg), key=min)
    mean_radius = np.array([np.average(radius[np.array(sorted(c))-1], weights=length[np.array(sorted(c))-1])
                            for c in components])
    fit = KMeans(n_clusters=2, n_init=30, random_state=0).fit(np.log(mean_radius)[:, None])
    thick = fit.labels_ == np.argmax(fit.cluster_centers_[:, 0])
    boundary = float(np.exp(fit.cluster_centers_.mean()))
    selected = sorted(bid for c, keep in zip(components, thick) if keep for bid in c)
    cc_rows = []
    for cid, (c, r, keep) in enumerate(zip(components, mean_radius, thick), 1):
        ids = np.array(sorted(c))
        cc_rows.append(dict(component_id=cid, branch_ids=ids.tolist(), branches=len(ids),
            length_um=float(length[ids-1].sum()), length_weighted_branch_radius_um=float(r),
            branches_from_former_lower=int(np.sum(original[ids-1] == 3)), retained=bool(keep)))
    result = morphology_context_labels(staged, endpoints, upper, selected, lower_transition_anchors=True)
    final = result['final_labels']
    connector_ids = set(result['connector_ids'])
    selected_ids = set(selected)
    voxel_counts = json.loads((SOURCE/'segmentation.json').read_text())['voxel_counts']
    voxel = np.array([voxel_counts.get(str(i), 0) for i in range(1, len(original)+1)], np.int64)
    records = []
    for i in range(len(original)):
        bid = i+1
        if original[i] == 1:
            reason = 'original_capillary_fixed'
        elif final[i] == 2:
            reason = 'upper10_cc_retained'
        elif final[i] == 3:
            reason = 'lower_cc_survives_size_filter_and_is_in_bottom_position_group'
        elif bid in connector_ids:
            reason = 'individual_opposite_endpoint_upper_penetrating_connector'
        elif bid in selected_ids:
            reason = 'thicker_rebuilt_penetrating_cc_after_lower_reassignment'
        elif final[i] == 6:
            reason = 'residual_branch_directly_touches_upper_penetrating_or_retained_lower'
        else:
            reason = 'residual_without_direct_retained_vessel_contact'
        records.append(dict(branch_id=bid, class_id=int(final[i]), class_name=NAMES[int(final[i])],
            original_class_id=int(original[i]), previous_class_id=int(previous[i]),
            original_lower_cc_id=int(lower_cc[i]), after_lower_cleanup=int(staged[i]),
            penetrating_candidate_cc_id=int(result['penetrating_cc_by_branch'][i]),
            after_penetrating_filter=int(result['after_penetrating_filter'][i]),
            after_connector_promotion=int(result['after_connector_promotion'][i]),
            connector_promoted=bid in connector_ids,
            touches_upper=bool(result['touches_retained_upper'][i]),
            touches_penetrating=bool(result['touches_final_penetrating'][i]),
            touches_lower=bool(result['touches_retained_lower'][i]),
            length_um=float(length[i]), radius_median_um=float(radius[i]), cached_voxels=int(voxel[i]), reason=reason))
    table(folder/'branch_classes.csv', records)
    write_json(folder/'penetrating_components.json', cc_rows)
    write_json(folder/'lower_components.json', lower_rows)
    for c in result['connector_details']:
        c['endpoint_global_xyz_nm'] = (graph['vertices'][np.array(c['endpoint_node_ids']), ::-1]+OFFSET).tolist()
    write_json(folder/'connectors.json', dict(branches=result['connector_details'],
        same_junction_only_candidates_not_promoted=result['same_junction_only_candidate_ids']))
    selection = dict(lower_dust_boundary_Lr_um2=lower_summary['dust_boundary_Lr_um2'],
        lower_y_boundary_um=lower_summary['primary']['boundary_y_um'],
        lower_y_weight='sum(branch length * branch median radius)',
        lower_bottom_cc_ids=lower_summary['primary_bottom_ids'],
        lower_dust_cc_ids=[r['component_id'] for r in lower_rows if r['proposed_stage_class'] == 5],
        lower_to_penetrating_cc_ids=[r['component_id'] for r in lower_rows if r['proposed_stage_class'] == 4],
        penetrating_refit_boundary_radius_um=boundary,
        penetrating_refit_centers_radius_um=np.sort(np.exp(fit.cluster_centers_[:, 0])).tolist(),
        penetrating_selected_cc_ids=[r['component_id'] for r in cc_rows if r['retained']],
        upper_branch_ids=upper, penetrating_selected_branch_ids=selected,
        connector_branch_ids=result['connector_ids'], lower_transition_anchor_ids=result['lower_transition_anchor_ids'])
    write_json(folder/'selection.json', selection)
    stages = ['after_upper_filter', 'after_penetrating_filter', 'after_connector_promotion', 'final_labels']
    save_arrays(folder/'postprocessing_labels.npz', branch_ids=np.arange(1, len(original)+1),
        original_labels=original, previous_labels=previous, after_lower_cleanup=staged,
        **{name: result[name] for name in stages})
    attributed = attach_attribute(graph, np.r_[0, original], 'original_vessel_class')
    attributed = attach_attribute(attributed, np.r_[0, previous], 'previous_cc_morphology_class')
    attributed = attach_attribute(attributed, np.r_[0, final], ATTRIBUTE)
    save_arrays(folder/'graph.npz', **attributed)
    legend = dict(attribute=ATTRIBUTE, classes=[dict(id=int(c), name=NAMES[int(c)], color=COLORS[int(c)])
        for c in np.unique(final)],
        method='Upper10; lower size then position cleanup; penetrating CC rebuild and log-radius refit; individual upper connectors; transitions from upper/penetrating/lower.',
        zero='Unowned shared junctions in sparse attributes; dense labels reuse existing branch ownership.')
    write_json(folder/'class_legend.json', legend)
    exported = export_skeletons(folder/'precomputed_skeletons', graph, branches, np.r_[0, final], OFFSET, ATTRIBUTE)
    change_rows = []
    for a in np.unique(previous):
        for b in np.unique(final):
            mask = (previous == a) & (final == b)
            if mask.any():
                change_rows.append(dict(from_class=int(a), to_class=int(b), branches=int(mask.sum()),
                    length_um=float(length[mask].sum()), cached_voxels=int(voxel[mask].sum())))
    table(folder/'changes_from_previous.csv', change_rows)
    lower_outcomes = [dict(component_id=r['component_id'], proposed_stage_class=r['proposed_stage_class'],
        branches=r['branches'], final_class_counts=counts(final[np.array(list(map(int, r['branch_ids'].split(';'))))-1])) for r in lower_rows]
    write_json(folder/'lower_final_outcomes.json', lower_outcomes)
    lower_only_transition = (final == 6) & result['touches_retained_lower'] & ~result['touches_retained_upper'] & ~result['touches_final_penetrating']
    summary = dict(previous_branch_counts=counts(previous), final_branch_counts=counts(final),
        lower_bottom_cc_count=10, lower_dust_cc_count=18, lower_nonbottom_cc_count=26,
        lower_staged_branches=counts(staged[original == 3]),
        penetrating_pool_branches=len(candidate_ids), penetrating_pool_ccs=len(components),
        penetrating_selected_ccs=int(thick.sum()), penetrating_selected_branches=len(selected),
        penetrating_radius_boundary_um=boundary, connector_count=len(connector_ids),
        lower_only_transition_branches=int(lower_only_transition.sum()),
        former_lower_final_counts=counts(final[original == 3]),
        promoted_lower_surviving_penetrating=int(np.sum((original == 3) & (staged == 4) & (final == 4))),
        changed_branches=int(np.sum(previous != final)),
        predicted_voxel_counts={str(c): int(voxel[final == c].sum()) for c in NAMES},
        original_capillary_fixed=True, upper10_fixed=True, skeleton_geometry_changed=False,
        junction_merge_applied=False, skeleton_export=exported,
        independent_checks_skipped_at_user_request=True, seconds=time.perf_counter()-start)
    write_json(folder/'summary.json', summary)
    print(json.dumps(dict(stage='skeleton_complete', **{key: summary[key] for key in
        ['final_branch_counts', 'penetrating_pool_ccs', 'penetrating_selected_ccs', 'penetrating_radius_boundary_um', 'connector_count', 'lower_only_transition_branches']})), flush=True)
    return summary, selection


def write_rules(out, s, selection, exported, elapsed):
    voxel = exported['variants']['lower_cleanup']['voxel_counts']
    rows = '\n'.join(f"| {NAMES[c]} | {s['previous_branch_counts'][str(c)]} | {s['final_branch_counts'][str(c)]} | {voxel.get(str(c), 0):,} |"
        for c in [1, 2, 3, 4, 6])
    text = f'''# Final classification tune before junction merging — November 8, 2026

New labeled skeleton and full HDF5/precomputed volume, using the accepted lower
cleanup proposal. All previous exports are preserved. Skeleton geometry and the
saved voxel-to-branch ownership are unchanged; no junction merge is applied.

## Updated rules, in order

1. Preserve original capillary-like labels. Retain the accepted top 10 upper CCs
   (90 branches); rejected upper branches enter the residual noncapillary pool.
2. For original lower CCs, use the accepted k2 split on log Σ(branch length ×
   branch median EDT radius). Its fitted boundary is
   **{selection['lower_dust_boundary_Lr_um2']:.6f} µm²**. The 18 tiny CCs / 18 branches
   enter the residual pool. This changes labels, not geometry.
3. For surviving lower CCs, use the accepted Y clustering weighted by ΣLr. The
   fitted boundary is **{selection['lower_y_boundary_um']:.6f} µm**. The bottom
   group keeps class 3: **10 CCs / 54 branches**. The other **26 CCs / 79 branches**
   join the penetrating candidate pool BEFORE its CC formation and thickness fit.
4. Rebuild CCs from original class 4 plus those 79 promoted lower branches.
   Cluster log(length-weighted mean branch median radius) into two groups and keep
   the thicker group. The new pool has **{s['penetrating_pool_ccs']} CCs /
   {s['penetrating_pool_branches']} branches**, with fitted radius boundary
   **{s['penetrating_radius_boundary_um']:.6f} µm**. Keep
   **{s['penetrating_selected_ccs']} CCs / {s['penetrating_selected_branches']} branches**;
   rejected candidates enter the residual pool. Upper/lower contact is not required.
5. Promote individual residual branches connecting a retained upper vessel to
   selected penetrating at opposite, distinct endpoints. This is one simultaneous
   pass, not a CC promotion or recursive propagation. The lower vessels do not
   participate in this connector exception. **{s['connector_count']} connectors** qualify.
6. Every remaining residual branch directly touching retained **upper, penetrating
   or lower thick** becomes transition. All other residual branches become
   capillary-like. Transitions do not propagate. Original capillary labels stay fixed.

The lower thresholds reuse the accepted diagnostic fit. The penetrating threshold
is refitted on the expanded candidate pool, so original penetrating CCs can merge
through the reassigned branches and their classifications can change.

## Result

| Class | Previous branches | New branches | Exported vessel voxels |
|---|---:|---:|---:|
{rows}

Of the 79 lower branches entering the penetrating pool,
**{s['promoted_lower_surviving_penetrating']}** finish as penetrating.
**{s['lower_only_transition_branches']} transition branches** receive support only
from retained lower thick vessels. Class 5 is an intermediate pool and is empty
in the final output. Counts describe geometric candidates, not independently
established anatomical identities.

## Outputs

- [Precomputed segmentation with matching skeletons](volume/precomputed/)
- [Standalone class skeletons](classification/precomputed_skeletons/)
- [HDF5 volume](volume/segmentation.h5), dataset `main`, ZYX
- [Graph with new node attributes](classification/graph.npz)
- [Branch classes and reasons](classification/branch_classes.csv)
- [Lower component outcomes](classification/lower_final_outcomes.json)
- [Rebuilt penetrating CCs](classification/penetrating_components.json)
- [Selections and fitted boundaries](classification/selection.json)
- [Changes from the accepted previous classification](classification/changes_from_previous.csv)

Registration is unchanged: shape ZYX624×3570×5144, resolution XYZ256×256×1280nm,
voxel offset XYZ1102,960,247. Colors and names are in
[class_legend.json](classification/class_legend.json).

## Runtime and check policy

Skeleton classification/export: **{s['seconds']:.2f} s**. Full volume export:
**{exported['seconds']:.2f} s**, with eight workers; writing kernel:
**{exported['execution']['seconds']:.2f} s**. Production elapsed to reporting:
**{elapsed:.2f} s**. Existing branch ownership is reused by exact class lookup.

At the user's request, standalone tests, independent skeleton readback,
exhaustive HDF5/precomputed voxel readback, and a full artifact-hash sweep were
skipped. The existing exporter retained its source provenance checks, per-tile
mask coverage/count checks and sampled HDF5/precomputed readback. This run has
**not** undergone the exhaustive verification performed for the previous baseline.

[Export metadata](export.json), [check policy](check_policy.json), and
[execution resources](export_resources.json) record what was performed.
'''
    (out/'rules.md').write_text(text)
    (out/'README.md').write_text(text)
    import markdown
    (out/'README.html').write_text('<!doctype html><meta charset="utf-8"><title>Lower cleanup and final vessel rules</title>'
        '<style>body{font:16px/1.6 system-ui;max-width:1150px;margin:35px auto;padding:0 24px;color:#263238}'
        'table{border-collapse:collapse}td,th{padding:6px 12px;border-bottom:1px solid #ccd5d8}a{color:#176396}</style>'
        + markdown.markdown(text, extensions=['tables']))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    start = time.perf_counter()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    write_json(out/'status.json', dict(status='running', phase='skeleton', exhaustive_verification=False))
    write_json(out/'plan.json', dict(source_run=str(SOURCE), accepted_baseline=str(BASELINE),
        lower_proposal=str(LOWER), lower_proposal_name='log2_survivors__Lr',
        penetrating_pool='Original class4 plus nonbottom nondust lower branches; rebuild CCs and refit log-radius k2.',
        transitions_from=['upper', 'penetrating', 'retained_lower'], connectors='upper--penetrating only, individual opposite-end branches',
        workers=args.workers, expected_graph_sha256=EXPECTED, user_requested_skip_checks=True))
    try:
        summary, selection = classify(out)
        write_json(out/'status.json', dict(status='running', phase='volume_projection', skeleton_complete=True,
                                         exhaustive_verification=False))
        variants = dict(lower_cleanup=dict(class_table=out/'classification/branch_classes.csv',
            destination=out/'volume', attribute=ATTRIBUTE, legend=out/'classification/class_legend.json'))
        with measured() as resources:
            exported = project_class_variants(SOURCE, variants, workers=args.workers, precomputed=True,
                voxel_offset_xyz=[1102, 960, 247], expected_graph_sha256=EXPECTED)
        write_json(out/'export.json', exported)
        write_json(out/'export_resources.json', resources)
        write_json(out/'check_policy.json', dict(user_requested_skip_checks=True,
            standalone_tests_run=False, independent_skeleton_readback=False,
            exhaustive_volume_readback=False, full_artifact_hash_sweep=False,
            builtin_exporter_source_checks=True, builtin_mask_coverage_and_counts=True,
            builtin_sampled_readback_cutouts=len(exported['variants']['lower_cleanup']['precomputed_readback_cutouts'])))
        write_rules(out, summary, selection, exported, time.perf_counter()-start)
        repo = Path(__file__).resolve().parents[1]
        for name in ['scripts/project_lower_cleanup.py', 'scripts/benchmark_class_projection.py',
                     'src/VesselEMPy/context_postprocessing.py', 'src/VesselEMPy/class_projection.py',
                     'src/VesselEMPy/attributes.py']:
            target = out/'source_snapshot'/name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(repo/name, target)
        write_json(out/'status.json', dict(status='complete', skeleton_seconds=summary['seconds'],
            export_seconds=exported['seconds'], total_seconds=time.perf_counter()-start,
            exhaustive_verification=False, user_requested_skip_checks=True))
        print(json.dumps(dict(stage='complete', output=str(out), branch_counts=summary['final_branch_counts'],
                              total_seconds=time.perf_counter()-start)), flush=True)
    except BaseException as error:
        write_json(out/'status.json', dict(status='failed', error=str(error)))
        raise


if __name__ == '__main__':
    main()
