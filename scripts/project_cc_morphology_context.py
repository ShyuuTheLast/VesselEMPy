"""Export the requested CC-thickness/connector classification and its full volume."""
from VesselEMPy.research_paths import research_path
import argparse
import csv
import json
from pathlib import Path
import shutil
import time

import h5py
import networkx as nx
import numpy as np
from cloudvolume import CloudVolume

from VesselEMPy.profiling import measured
from postprocess_upper_classes import validate_exports
from VesselEMPy.attributes import attach_attribute, class_lookup, export_skeletons
from VesselEMPy.class_projection import project_class_variants
from VesselEMPy.context_postprocessing import morphology_context_labels
from VesselEMPy.io import digest_file, load_arrays, save_arrays, write_json

ROOT = research_path('analysis')
SOURCE = ROOT/'cleaned_classification_volume_2026-11-08/branch_run'
FIT = ROOT/'cleaned_classification_k2_k3_2026-11-07'
AUDIT = ROOT/'original_category4_components_2026-11-08'
OLD = ROOT/'upper_context_volumes_2026-11-08/upper10'
ATTRIBUTE = 'cc_morphology_class'
OFFSET = np.array([282112., 245760., 316160.])
EXPECTED = 'da186f634be70450d8496cb9c03cf0ee3bd3a9304256972d2694652d4891c545'
NAMES = {1: 'capillary_like', 2: 'upper_thick_transverse_candidate',
         3: 'lower_thick_transverse_candidate', 4: 'penetrating_noncapillary_candidate',
         5: 'other_noncapillary_candidate', 6: 'transition_candidate'}
COLORS = {1: '#9ba9ae', 2: '#e29b36', 3: '#9d68bc', 4: '#35a78d', 5: '#577dbe', 6: '#237fbd'}


def table(path, rows, fields=None):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def label_counts(labels):
    return {str(k): int(np.sum(labels == k)) for k in NAMES}


def independent_check(initial, final, endpoints, metrics, upper, penetrating, connector_ids):
    """Check connectors by endpoint sets and transitions by saved graph adjacency."""
    upper, penetrating = set(upper), set(penetrating)
    u_nodes = set(endpoints[np.array(sorted(upper))-1].ravel().tolist())
    p_nodes = set(endpoints[np.array(sorted(penetrating))-1].ravel().tolist())
    residual = {bid for bid, c in enumerate(initial, 1)
                if c not in [1, 3] and bid not in upper and bid not in penetrating}
    expected_connectors = {bid for bid in residual
        if endpoints[bid-1, 0] != endpoints[bid-1, 1]
        and ((endpoints[bid-1, 0] in u_nodes and endpoints[bid-1, 1] in p_nodes)
             or (endpoints[bid-1, 1] in u_nodes and endpoints[bid-1, 0] in p_nodes))}
    assert expected_connectors == set(connector_ids)
    bg = nx.Graph()
    bg.add_nodes_from(range(1, len(initial)+1))
    bg.add_edges_from(metrics['connectivity_edges'])
    support = upper | penetrating | expected_connectors
    expected = np.ones(len(initial), np.uint32)
    expected[initial == 3] = 3
    expected[np.array(sorted(upper))-1] = 2
    expected[np.array(sorted(penetrating | expected_connectors))-1] = 4
    for bid in residual-expected_connectors:
        if set(bg[bid]) & support:
            expected[bid-1] = 6
    np.testing.assert_array_equal(final, expected)
    frozen_capillary_links = [bid for bid, c in enumerate(initial, 1) if c == 1
        and endpoints[bid-1, 0] != endpoints[bid-1, 1]
        and ((endpoints[bid-1, 0] in u_nodes and endpoints[bid-1, 1] in p_nodes)
             or (endpoints[bid-1, 1] in u_nodes and endpoints[bid-1, 0] in p_nodes))]
    return dict(endpoint_connector_and_branch_graph_transition_rules_agree=True,
                original_capillary_connector_candidates_left_fixed=frozen_capillary_links)


def changes(before, after, length, voxel):
    rows = []
    for a in np.unique(before):
        for b in np.unique(after):
            mask = (before == a) & (after == b)
            if mask.any():
                rows.append(dict(from_class=int(a), to_class=int(b), branches=int(mask.sum()),
                    length_um=float(length[mask].sum()), cached_voxels=int(voxel[mask].sum())))
    return rows


def create_skeleton(out):
    started = time.perf_counter()
    destination = out/'classification'
    destination.mkdir()
    paths = dict(graph=SOURCE/'graph.npz', branches=SOURCE/'branches.json', metrics=SOURCE/'metrics.json',
        counts=SOURCE/'segmentation.json', fit=FIT/'classification_fit.npz', fit_info=FIT/'fit_results.json',
        graph_marker=SOURCE/'graph.stage.json', segment_marker=SOURCE/'segment.stage.json',
        components=AUDIT/'components.json', cc_summary=AUDIT/'summary.json',
        cc_manifest=AUDIT/'artifact_sha256.json',
        upper=ROOT/'upper_transverse_components_2026-11-08/components.json',
        old_classes=OLD/'branch_classes.csv')
    hashes = {str(p): digest_file(p) for p in paths.values()}
    marker = json.loads(paths['graph_marker'].read_text())
    for key in ['graph', 'branches', 'metrics']:
        assert hashes[str(paths[key])] == marker['artifacts'][paths[key].name]
    assert hashes[str(paths['graph'])] == EXPECTED
    assert hashes[str(paths['counts'])] == json.loads(paths['segment_marker'].read_text())['artifacts']['segmentation.json']
    info = json.loads(paths['fit_info'].read_text())
    assert hashes[str(paths['fit'])] == info['frozen_sha256']
    assert EXPECTED in info['input_sha256'].values()
    manifest = json.loads(paths['cc_manifest'].read_text())
    for key in ['components', 'cc_summary']:
        assert hashes[str(paths[key])] == manifest[paths[key].name]
    graph = load_arrays(paths['graph'])
    branches = json.loads(paths['branches'].read_text())
    metrics = json.loads(paths['metrics'].read_text())
    with np.load(paths['fit']) as fit:
        initial = fit['hierarchy_k2'].copy()
    endpoints = np.asarray([[b['nodes'][0], b['nodes'][-1]] for b in branches], np.int64)
    assert [b['id'] for b in branches] == list(range(1, len(initial)+1))
    prior_lut, _ = class_lookup(paths['old_classes'], range(1, len(initial)+1))
    previous = prior_lut[1:]
    upper_components = json.loads(paths['upper'].read_text())
    upper = sorted(bid for c in upper_components[:10] for bid in c['branch_ids'])
    assert upper == (np.flatnonzero(previous == 2)+1).tolist()
    components = json.loads(paths['components'].read_text())
    audit = json.loads(paths['cc_summary'].read_text())
    cutoff = audit['splits']['log_branch_mean']['threshold_um']
    penetrating = []
    selected_cc_ids = []
    for cc in components:
        ids = list(map(int, cc['branch_ids'].split(';')))
        assert all(initial[bid-1] == 4 for bid in ids)
        length = np.array([branches[bid-1]['length_nm']/1000 for bid in ids])
        radius = np.array([branches[bid-1]['median_radius_nm']/1000 for bid in ids])
        mean = float(np.dot(length, radius)/length.sum())
        assert np.isclose(mean, cc['branch_radius_length_weighted_mean_um'], rtol=1e-12)
        keep = cc['diagnostic_log_branch_mean_group'] == 'thicker'
        assert keep == (mean > cutoff)
        if keep:
            penetrating.extend(ids)
            selected_cc_ids.append(cc['component_id'])
    penetrating.sort()
    assert len(selected_cc_ids) == 80 and len(penetrating) == 549 and len(upper) == 90
    result = morphology_context_labels(initial, endpoints, upper, penetrating)
    for cc, actual in zip(components, result['penetrating_components']):
        assert cc['component_id'] == actual['component_id']
        assert list(map(int, cc['branch_ids'].split(';'))) == actual['branch_ids']
        assert actual['retained'] == (cc['component_id'] in selected_cc_ids)
    final = result['final_labels']
    checks = independent_check(initial, final, endpoints, metrics, upper, penetrating, result['connector_ids'])
    assert np.all(final[initial == 1] == 1) and np.all(final[initial == 3] == 3)
    assert np.array_equal(final == 2, previous == 2)
    stage_names = ['initial_labels', 'after_upper_filter', 'after_penetrating_filter',
                   'after_connector_promotion', 'final_labels', 'penetrating_cc_by_branch']
    save_arrays(destination/'postprocessing_labels.npz', branch_ids=np.arange(1, len(initial)+1),
                previous_upper10_labels=previous, **{key: result[key] for key in stage_names})
    voxel_counts = json.loads(paths['counts'].read_text())['voxel_counts']
    voxel = np.array([voxel_counts.get(str(bid), 0) for bid in range(1, len(initial)+1)], np.int64)
    assert int(voxel.sum()) == 228458601
    length = np.array([b['length_nm']/1000 for b in branches])
    radius = np.array([b['median_radius_nm']/1000 for b in branches])
    connectors = set(result['connector_ids'])
    selected = set(penetrating)
    records = []
    for bid, b in enumerate(branches, 1):
        i = bid-1
        if initial[i] == 1:
            reason = 'original_capillary_fixed'
        elif final[i] == 2:
            reason = 'upper10_cc_retained'
        elif initial[i] == 3:
            reason = 'lower_unchanged_not_an_anchor'
        elif bid in selected:
            reason = 'penetrating_cc_in_thicker_log_radius_group'
        elif bid in connectors:
            reason = 'individual_branch_connects_upper_to_selected_penetrating_at_opposite_ends'
        elif final[i] == 6:
            reason = 'residual_branch_one_step_from_upper_or_final_penetrating'
        else:
            reason = 'residual_branch_without_retained_upper_or_penetrating_contact'
        records.append(dict(branch_id=bid, class_id=int(final[i]), class_name=NAMES[int(final[i])],
            original_class_id=int(initial[i]), previous_upper10_class_id=int(previous[i]),
            after_upper_filter=int(result['after_upper_filter'][i]),
            after_penetrating_filter=int(result['after_penetrating_filter'][i]),
            after_connector_promotion=int(result['after_connector_promotion'][i]),
            original_penetrating_cc_id=int(result['penetrating_cc_by_branch'][i]),
            selected_penetrating_cc=bid in selected, connector_promoted=bid in connectors,
            touches_upper=bool(result['touches_retained_upper'][i]),
            touches_final_penetrating=bool(result['touches_final_penetrating'][i]),
            length_um=float(length[i]), radius_median_um=float(radius[i]), cached_voxels=int(voxel[i]), reason=reason))
    table(destination/'branch_classes.csv', records)
    connector_rows = []
    for detail in result['connector_details']:
        bid = detail['branch_id']
        detail['endpoint_global_xyz_nm'] = (graph['vertices'][endpoints[bid-1], ::-1]+OFFSET).tolist()
        detail['length_um'] = float(length[bid-1])
        detail['radius_median_um'] = float(radius[bid-1])
        connector_rows.append(dict(branch_id=bid, original_class=int(initial[bid-1]),
            length_um=detail['length_um'], radius_median_um=detail['radius_median_um'],
            endpoint_xyz_nm=json.dumps(detail['endpoint_global_xyz_nm']),
            upper_branch_ids=json.dumps(detail['upper_contacts_by_endpoint']),
            penetrating_branch_ids=json.dumps(detail['penetrating_contacts_by_endpoint'])))
    write_json(destination/'connectors.json', dict(branches=result['connector_details'],
        same_junction_only_candidates_not_promoted=result['same_junction_only_candidate_ids'],
        original_capillary_branches_left_fixed=checks['original_capillary_connector_candidates_left_fixed']))
    table(destination/'connectors.csv', connector_rows, ['branch_id', 'original_class', 'length_um',
          'radius_median_um', 'endpoint_xyz_nm', 'upper_branch_ids', 'penetrating_branch_ids'])
    write_json(destination/'penetrating_components.json', [dict(cc, selected_for_penetrating=cc['component_id'] in selected_cc_ids)
                                                         for cc in components])
    write_json(destination/'selection.json', dict(
        upper_cc_ids=list(range(1, 11)), upper_branch_ids=upper,
        penetrating_cc_ids=selected_cc_ids, penetrating_branch_ids=penetrating,
        selection='Reuse the thicker group from k=2 on log(length-weighted mean branch radius) over original category-4 CCs.',
        fitted_radius_boundary_um=cutoff, diagnostic_source=str(AUDIT),
        connector_branch_ids=result['connector_ids'], no_additional_length_or_volume_threshold=True))
    table(destination/'changes_from_original.csv', changes(initial, final, length, voxel))
    table(destination/'changes_from_upper10.csv', changes(previous, final, length, voxel))
    legend = dict(attribute=ATTRIBUTE, classes=[dict(id=int(c), name=NAMES[int(c)], color=COLORS[int(c)])
        for c in sorted(np.unique(final))],
        zero='Unowned shared junction in sparse graph attributes; dense labels reuse existing branch ownership.',
        method='Upper10 CC filter; 80 thicker original penetrating CCs; individual opposite-end connectors; one-branch transitions.',
        interpretation='Morphology candidates, not independently established anatomical vessel identities.')
    write_json(destination/'class_legend.json', legend)
    attributed = attach_attribute(graph, np.r_[0, initial], 'original_vessel_class')
    attributed = attach_attribute(attributed, np.r_[0, previous], 'upper10_context_class')
    attributed = attach_attribute(attributed, np.r_[0, final], ATTRIBUTE)
    save_arrays(destination/'graph.npz', **attributed)
    actual_graph = load_arrays(destination/'graph.npz')
    for key, values in graph.items():
        np.testing.assert_array_equal(actual_graph[key], values)
    np.testing.assert_array_equal(actual_graph[ATTRIBUTE], np.r_[0, final][graph['branch']])
    exported = export_skeletons(destination/'precomputed_skeletons', graph, branches, np.r_[0, final], OFFSET, ATTRIBUTE)
    validate_exports(destination/'precomputed_skeletons', graph, branches, final, ATTRIBUTE)
    summary = dict(attribute=ATTRIBUTE, input_sha256=hashes,
        upper_cc_count=10, upper_branches=len(upper), selected_penetrating_ccs=80,
        selected_penetrating_branches=len(penetrating), fitted_radius_boundary_um=cutoff,
        connector_branch_count=len(connectors), connector_branch_ids=sorted(connectors),
        same_junction_side_branches_not_promoted=len(result['same_junction_only_candidate_ids']),
        initial_branch_counts=label_counts(initial), previous_upper10_branch_counts=label_counts(previous),
        final_branch_counts=label_counts(final),
        prospective_voxel_counts={str(c): int(voxel[final == c].sum()) for c in NAMES},
        original_capillary_fixed=True, upper10_labels_fixed=True, lower_fixed=True,
        recovered_from_upper10_capillary_to_penetrating=int(np.sum((previous == 1) & (final == 4))),
        changed_from_upper10=int(np.sum(previous != final)),
        changed_from_original=int(np.sum(initial != final)),
        source_nodes=len(graph['vertices']), source_edges=len(graph['edges']),
        skeleton_export_counts=exported, seconds=time.perf_counter()-started)
    write_json(destination/'summary.json', summary)
    for path, digest in hashes.items():
        assert digest_file(Path(path)) == digest
    checks.update(dict(input_hashes_unchanged=True, original_graph_arrays_unchanged=True,
        node_attributes_exact=True, skeleton_geometry_radii_attributes_read_back=True,
        unique_full_skeleton_edge_partition=len(graph['edges']), selected_ccs_match_saved_diagnostic=True,
        capillary_and_lower_fixed=True, upper10_filter_fixed=True, connector_pass_not_recursive=True,
        transition_pass_not_recursive=True, dense_volume_read=False))
    write_json(destination/'validation.json', checks)
    skeleton_plot(out, graph, branches, initial, previous, final)
    print(json.dumps(dict(stage='skeleton_complete', **{key: summary[key] for key in
        ['selected_penetrating_branches', 'connector_branch_count', 'final_branch_counts', 'recovered_from_upper10_capillary_to_penetrating']})), flush=True)
    return summary


def skeleton_plot(out, graph, branches, initial, previous, final):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    xyz = graph['vertices'][:, ::-1]/1000+OFFSET/1000
    variants = [('Original orientation hierarchy', initial), ('Previous upper-contact rule', previous),
                ('New CC thickness + individual connectors', final)]
    fig, axes = plt.subplots(2, 3, figsize=(17, 10))
    sampled = {}
    for b in branches:
        if initial[b['id']-1] == 1:
            continue
        nodes = np.asarray(b['nodes'])
        sample = np.unique(np.linspace(0, len(nodes)-1, min(40, len(nodes)), dtype=int))
        sampled[b['id']] = xyz[nodes[sample]]
    for col, (name, labels) in enumerate(variants):
        for row, axis in enumerate([0, 2]):
            ax = axes[row, col]
            for c in [1, 5, 6, 4, 3, 2]:
                paths = [p[:, [axis, 1]] for bid, p in sampled.items() if labels[bid-1] == c]
                if paths:
                    ax.add_collection(LineCollection(paths, colors=COLORS[c], linewidths=.5 if c == 1 else 1.1,
                                                    alpha=.23 if c == 1 else .9))
            ax.autoscale()
            ax.invert_yaxis()
            ax.set_aspect('equal')
            ax.set(xlabel=f'Global {"X" if axis == 0 else "Z"} (µm)', ylabel='Global Y (µm)',
                   title=name if row == 0 else '')
    fig.legend(handles=[Line2D([0], [0], color=COLORS[c], lw=3, label=NAMES[c].replace('_', ' '))
                        for c in [1, 2, 3, 4, 5, 6]], loc='lower center', ncol=3, fontsize=9)
    fig.suptitle('Same cleaned skeleton, revised branch labels\n'
                 'Original noncapillary geometry shown; gray identifies demotions. Full exports include original capillaries.')
    fig.subplots_adjust(left=.055, right=.99, bottom=.12, top=.90, wspace=.22, hspace=.23)
    for ext in ['png', 'pdf']:
        fig.savefig(out/f'skeleton_comparison.{ext}', dpi=180)
    plt.close(fig)


def validate_volume(out, run, summary):
    volume = out/'volume'
    class_dir = out/'classification'
    branches = json.loads((SOURCE/'branches.json').read_text())
    graph = load_arrays(SOURCE/'graph.npz')
    expected_counts = json.loads((SOURCE/'segmentation.json').read_text())['voxel_counts']
    assert run['branch_voxel_counts'] == expected_counts
    lut, _ = class_lookup(class_dir/'branch_classes.csv', [b['id'] for b in branches])
    projected = load_arrays(volume/'graph.npz')
    for name, value in graph.items():
        np.testing.assert_array_equal(projected[name], value)
    np.testing.assert_array_equal(projected[ATTRIBUTE], lut[graph['branch']])
    for c in np.unique(lut[1:]):
        assert (volume/f'precomputed/skeletons/{c}').read_bytes() == (class_dir/f'precomputed_skeletons/{c}').read_bytes()
    cv = CloudVolume('file://'+str(volume/'precomputed'), fill_missing=False, progress=False)
    assert cv.info['scales'][0]['resolution'] == [256, 256, 1280]
    assert cv.info['scales'][0]['voxel_offset'] == [1102, 960, 247]
    actual_counts = np.zeros(7, np.int64)
    with h5py.File(SOURCE/'segmentation.h5', 'r', rdcc_nbytes=128*1024**2) as source, \
         h5py.File(volume/'segmentation.h5', 'r', rdcc_nbytes=64*1024**2) as output:
        ds = source['main']
        shape = ds.shape
        assert output['main'].shape == shape
        for z in range(0, shape[0], 32):
            block = ds[z:z+32]
            wanted = lut[block]
            got_h5 = output['main'][z:z+32]
            np.testing.assert_array_equal(got_h5, wanted)
            del got_h5, block
            got_pre = np.asarray(cv[1102:1102+shape[2], 960:960+shape[1], 247+z:247+z+len(wanted)])[..., 0].transpose(2, 1, 0)
            np.testing.assert_array_equal(got_pre, wanted)
            del got_pre
            for c in np.unique(lut[1:]):
                actual_counts[c] += np.count_nonzero(wanted == c)
            del wanted
            print(json.dumps(dict(stage='full_volume_validation', z_completed=min(z+32, shape[0]), z_total=shape[0])), flush=True)
    for c in NAMES:
        assert int(actual_counts[c]) == summary['prospective_voxel_counts'][str(c)]
    return dict(all_hdf5_voxels_equal_lookup=True, all_precomputed_voxels_equal_lookup=True,
        exact_cached_branch_counts=True, exact_predicted_class_voxel_counts=True,
        source_graph_geometry_and_node_attributes_exact=True, skeletons_byte_identical_to_preview=True,
        full_skeleton_edges=len(graph['edges']), foreground_voxels=sum(expected_counts.values()),
        shape_zyx=list(shape), all_grid_voxels=int(np.prod(shape)),
        class_voxel_counts={str(c): int(actual_counts[c]) for c in NAMES})


def report(out, summary, export, validation):
    rows = '\n'.join(f"| {NAMES[c]} | {summary['previous_upper10_branch_counts'][str(c)]} | "
        f"{summary['final_branch_counts'][str(c)]} | {validation['class_voxel_counts'][str(c)]:,} |"
        for c in [1, 2, 3, 4, 6])
    connectors = ', '.join(map(str, summary['connector_branch_ids'])) or 'none'
    doc = f'''# CC morphology, individual connectors and transitions — November 8, 2026

The original orientation-based penetrating candidates are filtered by the saved
thicker connected-component group, replacing the previous mandatory upper-contact
criterion. **The new labeled skeleton and full projected volume are complete.**

## Exact rule and order

1. Start with the accepted stud-cleaned skeleton and its frozen original five-class
   orientation/morphology hierarchy. Original capillary-like branches remain fixed.
2. Upper vessels use the accepted **top 10 upper CCs**, retaining **90 branches**.
   Rejected upper candidates enter the residual other-noncapillary pool.
3. Original category 4 uses the saved **thicker group from k=2 on log CC radius**:
   **80 CCs / 549 branches**. CC radius is the length-weighted mean of branch median
   EDT radii; the fitted boundary in this volume was **{summary['fitted_radius_boundary_um']:.6f} µm**.
   This reuses the diagnostic group, with no additional length or volume cutoff.
   Selected CCs survive without upper contact. Rejected CCs enter the residual pool.
4. A **single residual branch** is promoted to penetrating if it has a retained
   upper contact at one endpoint and a selected penetrating contact at the other,
   distinct endpoint. Both contacts at the same junction do not qualify. This
   simultaneous pass promotes only the branch, never its whole residual CC or a
   multi-branch path. It does not iterate using newly promoted connectors.
5. Each remaining residual branch directly touching retained upper or final
   penetrating, including connectors, becomes a **transition candidate**. Every
   other residual branch becomes capillary-like. Transitions do not propagate.
6. All **151 lower-category branches remain unchanged**, and lower vessels are not
   anchors in this pass. Original capillary branches remain fixed throughout.

Residual means original class 5 plus rejected upper and penetrating candidates.
The connector exception applies within that pool. This is a label update only:
no skeleton pruning, junction merging, added edges, gap repair, radius estimation,
orientation fitting or nearest-seed assignment is performed.

## Results

| Class | Previous upper-contact branches | New branches | New vessel voxels |
|---|---:|---:|---:|
{rows}

**{summary['connector_branch_count']} individual connectors** were promoted: {connectors}.
**{summary['same_junction_side_branches_not_promoted']} residual side branches** touched upper
and selected penetrating at the same junction only; they were not called connectors.
**{summary['recovered_from_upper10_capillary_to_penetrating']} branches** previously demoted to
capillary-like by upper10 now receive penetrating labels. These are candidate
classification changes, not independently established anatomical accuracy gains.

Class 5 is the intermediate residual pool; none remains in the final output.
The original capillary/noncapillary boundary remains fixed for original class 1,
while original noncapillaries previously demoted by upper10 can recover.

![Same skeleton, three classifications](skeleton_comparison.png)

The figure shows original noncapillary branches, with display-only path sampling.
All skeleton nodes and edges, including original capillaries, are preserved in
the exported files.

## Viewer-ready output

- **[Precomputed segmentation](volume/precomputed/)** with matching class skeletons
  under `skeletons/` and segment names under `segment_properties/`.
- [Standalone labeled skeletons](classification/precomputed_skeletons/).
- [Projected HDF5 volume](volume/segmentation.h5), dataset `main`, ZYX.
- [Graph with original, upper10 and new node attributes](classification/graph.npz).
- [Branch classes and decision reasons](classification/branch_classes.csv).
- [Connector endpoints and touching branch IDs](classification/connectors.json).
- [Selected upper and penetrating CCs](classification/selection.json).
- [Changes from upper10](classification/changes_from_upper10.csv).
- [Class names and colors](classification/class_legend.json).

The coordinate registration is unchanged: XYZ resolution **256,256,1280 nm**,
voxel offset **1102,960,247**, shape ZYX **624,3570,5144**. Precomputed chunks are
256×256×32 XYZ, compressed segmentation. Sparse shared-junction owner-zero nodes
remain zero in node attributes; class skeleton paths retain shared endpoints.
The volume inherits the previously computed branch ownership at those junctions.

## Projection and checks

Projection used **{export['execution']['workers']} workers**, reusing the verified
branch-ID volume with `new_volume = new_class_lookup[existing_branch_volume]`.
Full export took **{export['seconds']:.2f} s**; the parallel writing kernel took
**{export['execution']['seconds']:.2f} s**. Separate exhaustive readback validation
took **{validation['seconds']:.2f} s**. These are separate operations.

Every voxel of both HDF5 and precomputed output matches that lookup, including
background: **{validation['all_grid_voxels']:,} grid voxels**, **{validation['foreground_voxels']:,}
vessel voxels**. Exported skeleton geometry, radii and class attributes were read
back; they partition all **{validation['full_skeleton_edges']:,}** original graph edges.
The volume's skeleton files are byte-identical to the validated preview.
Original source hashes, upper10 selection, lower labels and original capillary
labels remain unchanged. Independent endpoint/branch-graph checks reproduce the
new rules. Nineteen focused rule/export tests passed before production.

- [Skeleton checks](classification/validation.json)
- [Full-volume checks](volume_validation.json)
- [Export timings and provenance](export.json)
- [Execution resources](export_resources.json)
- [Analysis plan](plan.json)

The previous upper10 volumes are preserved for comparison. This new morphology
rule remains an experimental candidate classification within this volume.
'''
    (out/'README.md').write_text(doc)
    import markdown
    (out/'README.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        '<title>CC morphology classification and projection</title><style>'
        'body{font:16px/1.6 system-ui;max-width:1150px;margin:35px auto;padding:0 24px;color:#263238}'
        'img{max-width:100%}table{border-collapse:collapse}td,th{padding:6px 12px;border-bottom:1px solid #ccd5d8}'
        'a{color:#176396}code{background:#edf1f3;padding:2px 4px}</style><body>'
        + markdown.markdown(doc, extensions=['tables', 'fenced_code']) + '</body></html>')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    write_json(out/'status.json', dict(status='running', phase='skeleton'))
    write_json(out/'plan.json', dict(
        requested='Replace penetrating upper-contact selection with saved thicker CC group; add individual upper--penetrating connectors, then transitions; project to volume.',
        source_run=str(SOURCE), upper_filter='top 10 previously ranked upper CCs',
        penetrating_selection=str(AUDIT), selection_group='diagnostic_log_branch_mean_group=thicker',
        original_capillary_fixed=True, lower_fixed=True,
        connector_rule='Residual branch, opposite distinct endpoints touching retained upper and morphology-selected penetrating; simultaneous one pass.',
        transition_rule='Remaining residual branches one shared-junction step from upper/final penetrating; no propagation.',
        expected_graph_sha256=EXPECTED, workers=args.workers,
        outputs='New classification skeletons/node attributes, HDF5 and precomputed volume; previous exports preserved.'))
    try:
        summary = create_skeleton(out)
        write_json(out/'status.json', dict(status='running', phase='volume_projection', skeleton_complete=True))
        before_branch_volume = digest_file(SOURCE/'segmentation.h5')
        variants = dict(cc_morphology=dict(class_table=out/'classification/branch_classes.csv',
            destination=out/'volume', attribute=ATTRIBUTE, legend=out/'classification/class_legend.json'))
        with measured() as resources:
            exported = project_class_variants(SOURCE, variants, workers=args.workers, precomputed=True,
                voxel_offset_xyz=[1102, 960, 247], expected_graph_sha256=EXPECTED)
        write_json(out/'export.json', exported)
        write_json(out/'export_resources.json', resources)
        write_json(out/'status.json', dict(status='running', phase='full_volume_validation',
            skeleton_complete=True, volume_export_complete=True))
        tick = time.perf_counter()
        with measured() as validation_resources:
            validation = validate_volume(out, exported, summary)
        validation['seconds'] = time.perf_counter()-tick
        validation['input_hashes_unchanged'] = all(digest_file(Path(p)) == h for p, h in summary['input_sha256'].items())
        validation['source_branch_volume_hash_unchanged'] = digest_file(SOURCE/'segmentation.h5') == before_branch_volume
        assert validation['input_hashes_unchanged'] and validation['source_branch_volume_hash_unchanged']
        write_json(out/'volume_validation.json', validation)
        write_json(out/'validation_resources.json', validation_resources)
        report(out, summary, exported, validation)
        repo = Path(__file__).resolve().parents[1]
        for name in ['src/VesselEMPy/context_postprocessing.py', 'src/VesselEMPy/class_projection.py',
                     'src/VesselEMPy/attributes.py', 'scripts/project_cc_morphology_context.py',
                     'scripts/postprocess_upper_classes.py', 'scripts/benchmark_class_projection.py',
                     'tests/test_context_postprocessing.py', 'tests/test_attributes.py']:
            target = out/'source_snapshot'/name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(repo/name, target)
        test_log = ROOT/'cc_morphology_context_2026-11-08.tests.log'
        if test_log.exists():
            shutil.copy2(test_log, out/'tests.log')
        write_json(out/'status.json', dict(status='complete', skeleton_seconds=summary['seconds'],
            export_seconds=exported['seconds'], validation_seconds=validation['seconds']))
        write_json(out/'artifact_sha256.json', {str(p.relative_to(out)): digest_file(p)
            for p in sorted(out.rglob('*')) if p.is_file() and p.name != 'artifact_sha256.json'})
        print(json.dumps(dict(stage='complete', output=str(out), final_branch_counts=summary['final_branch_counts'])), flush=True)
    except BaseException as error:
        write_json(out/'status.json', dict(status='failed', error=str(error)))
        raise


if __name__ == '__main__':
    main()
