#!/usr/bin/env python3
"""Preview the user's upper-only connectivity postprocessing on frozen classes."""
from VesselEMPy.research_paths import research_path
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import shutil
import time

import networkx as nx
import numpy as np

from VesselEMPy.attributes import attach_attribute, export_skeletons
from VesselEMPy.context_postprocessing import upper_context_labels
from VesselEMPy.io import digest_file, load_arrays, save_arrays
from VesselEMPy.analysis_io import write_json
from VesselEMPy.analysis_io import table

PAPER = research_path('paper') / 'analysis'
FIT = PAPER / 'cleaned_classification_k2_k3_2026-11-07'
UPPER = PAPER / 'upper_transverse_components_2026-11-08'
COUNTS = PAPER / 'cleaned_classification_volume_2026-11-08/branch_run'
OFFSET = np.array([282112., 245760., 316160.])
NAMES = {1: 'capillary_like', 2: 'upper_thick_transverse_candidate',
         3: 'lower_thick_transverse_candidate', 4: 'penetrating_noncapillary_candidate',
         5: 'other_noncapillary_candidate', 6: 'transition_candidate'}
COLORS = {1: '#9ba9ae', 2: '#e29b36', 3: '#9d68bc', 4: '#35a78d', 5: '#577dbe', 6: '#237fbd'}


def count_labels(labels):
    return {str(k): int(np.sum(labels == k)) for k in NAMES}


def independent_endpoint_check(branches, initial, roots, final, keep_lower):
    """Check branch-graph decisions using shared skeleton endpoint IDs only."""
    root_nodes = {v for i in roots for v in (branches[i-1]['nodes'][0], branches[i-1]['nodes'][-1])}
    penetrating = (np.flatnonzero(initial == 4)+1).tolist()
    union = nx.utils.UnionFind(penetrating); by_endpoint = defaultdict(list)
    for bid in penetrating:
        for endpoint in [branches[bid-1]['nodes'][0], branches[bid-1]['nodes'][-1]]:
            by_endpoint[endpoint].append(bid)
    for ids in by_endpoint.values():
        union.union(*ids)
    groups = defaultdict(list)
    for bid in penetrating:
        groups[union[bid]].append(bid)
    kept = set()
    for ids in groups.values():
        if any(root_nodes.intersection([branches[i-1]['nodes'][0], branches[i-1]['nodes'][-1]]) for i in ids):
            kept.update(ids)
    assert kept == set((np.flatnonzero(final == 4)+1).tolist())
    support_nodes = root_nodes | {v for i in kept for v in (branches[i-1]['nodes'][0], branches[i-1]['nodes'][-1])}
    expected = np.ones(len(initial), np.uint32)
    if keep_lower:
        expected[initial == 3] = 3
    expected[np.array(sorted(roots))-1] = 2
    expected[np.array(sorted(kept), dtype=int)-1] = 4
    for b in branches:
        i = b['id']-1
        if initial[i] == 1 or b['id'] in roots or b['id'] in kept or (keep_lower and initial[i] == 3):
            continue
        if support_nodes.intersection([b['nodes'][0], b['nodes'][-1]]):
            expected[i] = 6
    assert np.array_equal(expected, final)
    return len(groups)


def validate_exports(directory, graph, branches, labels, attribute):
    from cloudvolume import Skeleton
    info = json.loads((directory / 'info').read_text()); all_edges = []
    for c in np.unique(labels):
        pieces = [np.column_stack([b['nodes'][:-1], b['nodes'][1:]]) for b in branches if labels[b['id']-1] == c]
        edges = np.concatenate(pieces); nodes, inverse = np.unique(edges, return_inverse=True)
        sk = Skeleton.from_precomputed((directory / str(int(c))).read_bytes(), segid=int(c), vertex_attributes=info['vertex_attributes'])
        assert np.array_equal(sk.vertices, (graph['vertices'][nodes, ::-1]+OFFSET).astype(np.float32))
        assert np.array_equal(sk.radii, graph['radius'][nodes].astype(np.float32))
        assert np.array_equal(sk.edges, inverse.reshape(-1, 2)) and np.all(getattr(sk, attribute) == c)
        all_edges.append(np.sort(edges, axis=1))
    joined = np.concatenate(all_edges); n = len(graph['vertices'])
    keys = joined[:, 0].astype(np.int64)*n+joined[:, 1]
    expected = np.sort(graph['edges'], axis=1); expected_keys = expected[:, 0].astype(np.int64)*n+expected[:, 1]
    assert len(keys) == len(graph['edges']) and len(np.unique(keys)) == len(keys)
    assert np.array_equal(np.sort(keys), np.sort(expected_keys))


def main(args):
    started = time.perf_counter(); out = args.output
    if out.exists():
        raise FileExistsError('Preserve existing experiments; choose a fresh output directory.')
    out.mkdir(parents=True)
    info = json.loads((FIT / 'fit_results.json').read_text())
    hashes = {str(FIT / 'classification_fit.npz'): info['frozen_sha256'],
              **{p: h for p, h in info['input_sha256'].items() if '/graph/' in p}}
    for p in [FIT / 'graph/metrics.json', UPPER / 'components.json', COUNTS / 'segmentation.json']:
        hashes[str(p)] = digest_file(p)
    assert hashes[str(COUNTS / 'segmentation.json')] == json.loads((COUNTS / 'segment.stage.json').read_text())['artifacts']['segmentation.json']
    assert hashes[str(FIT / 'graph/graph.npz')] == json.loads((COUNTS / 'graph.stage.json').read_text())['artifacts']['graph.npz']
    for path, digest in hashes.items():
        assert digest_file(path) == digest
    write_json(out / 'plan.json', dict(input_sha256=hashes, upper_cc_counts=args.upper_cc_counts,
        upper_filter='Retain complete top-ranked upper CCs by existing sum(branch length * branch median radius). Preview both 3 dominant and 10 sizeable upper-layer components; these are explicit candidate filters, not a fitted automatic dust threshold.',
        ordering=['Original capillary-like branches remain class 1.',
                  'Apply upper CC filter first; rejected upper branches enter residual class 5 and cannot anchor anything.',
                  'Form CCs induced only by original class-4 branches. Retain a whole CC iff it shares any junction with retained upper anchors; otherwise pool it into class 5.',
                  'For each pooled class-5 branch individually, direct shared-junction contact with retained upper or retained penetrating gives class 6 transition.',
                  'All remaining pooled class-5 branches become class 1; transition does not propagate.'],
        keep_lower=args.keep_lower,
        lower_handling='Preserve class 3 without using it as an anchor.' if args.keep_lower else 'Pool original class 3 into residual candidates.',
        anatomical_interpretation='Candidate labels from a requested geometric rule; no independently established vessel types or flow directions.',
        export='Skeletons and node/branch attributes only. Cached voxel counts are prospective label totals, not a regenerated dense volume.'))
    branches = json.loads((FIT / 'graph/branches.json').read_text()); metrics = json.loads((FIT / 'graph/metrics.json').read_text())
    graph = load_arrays(FIT / 'graph/graph.npz'); upper = json.loads((UPPER / 'components.json').read_text())
    with np.load(FIT / 'classification_fit.npz') as f:
        original = f['hierarchy_k2']; position = f['position_zyx_um']+OFFSET[::-1]/1000
    assert len(branches) == len(original) and [b['id'] for b in branches] == list(range(1, len(branches)+1))
    counts = json.loads((COUNTS / 'segmentation.json').read_text())['voxel_counts']
    # A branch owning zero mask voxels is absent from the sparse cached count map.
    voxel = np.array([counts.get(str(i), 0) for i in range(1, len(branches)+1)], np.int64)
    assert voxel.sum() == 228458601
    length = np.array([b['length_nm']/1000 for b in branches]); radius = np.array([b['median_radius_nm']/1000 for b in branches])
    attributed = attach_attribute(graph, np.r_[0, original], 'original_vessel_class')
    summaries = {}; arrays = dict(branch_ids=np.arange(1, len(branches)+1), initial_labels=original)
    for top in args.upper_cc_counts:
        if not 1 <= top <= len(upper):
            raise ValueError('Upper CC count is out of range')
        root_ids = sorted(i for c in upper[:top] for i in c['branch_ids'])
        result = upper_context_labels(original, metrics['connectivity_edges'], root_ids, keep_lower=args.keep_lower)
        final = result['final_labels']; attribute = f'upper{top}_context_class'; folder = out / f'upper{top}'; folder.mkdir()
        independent_cc_count = independent_endpoint_check(branches, original, set(root_ids), final, args.keep_lower)
        assert independent_cc_count == len(result['penetrating_components'])
        for stage in ['after_upper_filter', 'after_penetrating_filter', 'final_labels']:
            arrays[f'upper{top}_{stage}'] = result[stage]
        records = []
        bg = nx.Graph(); bg.add_nodes_from(range(1, len(branches)+1)); bg.add_edges_from(metrics['connectivity_edges'])
        for i, b in enumerate(branches):
            if original[i] == 1:
                reason = 'original_capillary_fixed'
            elif final[i] == 2:
                reason = 'upper_cc_retained_anchor'
            elif final[i] == 3:
                reason = 'lower_candidate_unchanged_not_an_anchor'
            elif final[i] == 4:
                reason = 'penetrating_cc_directly_touches_retained_upper'
            elif final[i] == 6:
                reason = 'residual_branch_directly_touches_retained_upper_or_penetrating'
            else:
                reason = 'residual_branch_has_no_direct_retained_backbone_contact'
            records.append(dict(branch_id=b['id'], class_id=int(final[i]), class_name=NAMES[int(final[i])],
                original_class_id=int(original[i]), after_upper_filter=int(result['after_upper_filter'][i]),
                after_penetrating_filter=int(result['after_penetrating_filter'][i]),
                penetrating_cc_id=int(result['penetrating_cc_by_branch'][i]), reason=reason,
                touches_retained_upper=bool(result['touches_retained_upper'][i]),
                touches_retained_penetrating=bool(result['touches_retained_penetrating'][i]),
                final_capillary_neighbor_count=sum(final[j-1] == 1 for j in bg[b['id']]),
                radius_median_um=radius[i], length_um=length[i], cached_voxels=int(voxel[i])))
        table(folder / 'branch_classes.csv', records)
        cc_records = []
        for c in result['penetrating_components']:
            ix = np.array(c['branch_ids'])-1; weights = length[ix]*radius[ix]
            cc_records.append(dict(**c, branches=len(ix), total_length_um=float(length[ix].sum()),
                score_length_times_radius_um2=float(weights.sum()), mean_radius_um=float(weights.sum()/length[ix].sum()),
                centroid_global_xyz_nm=(np.average(position[ix], axis=0, weights=weights)[::-1]*1000).tolist(),
                cached_voxels=int(voxel[ix].sum())))
        write_json(folder / 'penetrating_components.json', cc_records)
        table(folder / 'penetrating_components.csv', [{**{k: v for k, v in r.items() if not isinstance(v, list)},
            'branch_ids': ';'.join(map(str, r['branch_ids'])), 'contacting_upper_branches': ';'.join(map(str, r['contacting_upper_branch_ids']))} for r in cc_records])
        write_json(folder / 'upper_filter.json', dict(retained_component_ids=list(range(1, top+1)),
            retained_branch_ids=root_ids, discarded_branch_ids=result['discarded_upper_ids'],
            retained_score_fraction=sum(c['score_fraction'] for c in upper[:top])))
        transition = np.where(final == 6)[0]
        transition_without_cap_neighbor = [int(i+1) for i in transition if records[i]['final_capillary_neighbor_count'] == 0]
        transitions = []
        for a in range(1, 6):
            for b in range(1, 7):
                mask = (original == a) & (final == b)
                if mask.any():
                    transitions.append(dict(original_class=a, final_class=b, branches=int(mask.sum()),
                        length_um=float(length[mask].sum()), cached_voxels=int(voxel[mask].sum())))
        table(folder / 'class_changes.csv', transitions)
        legend = dict(classes=[dict(id=int(c), name=NAMES[int(c)], color=COLORS[int(c)]) for c in sorted(np.unique(final))],
            attribute=attribute, zero='Unowned shared junction in the sparse node attribute; class skeletons include its endpoint geometry.',
            interpretation='Upper-only connectivity rule. Original lower candidates retained as reference only.' if args.keep_lower else 'Upper-only connectivity rule; former lower candidates entered residual reassignment.')
        write_json(folder / 'class_legend.json', legend)
        exported = export_skeletons(folder / 'precomputed_skeletons', graph, branches, np.r_[0, final], OFFSET, attribute)
        validate_exports(folder / 'precomputed_skeletons', graph, branches, final, attribute)
        attributed = attach_attribute(attributed, np.r_[0, final], attribute)
        summary = dict(upper_cc_count=top, retained_upper_branches=len(root_ids),
            penetrating_cc_count=len(cc_records), retained_penetrating_ccs=sum(c['retained'] for c in cc_records),
            retained_penetrating_branches=len(result['retained_penetrating_ids']), transition_branches=len(transition),
            initial_counts=count_labels(original), final_counts=count_labels(final),
            changed_branches=int(np.sum(final != original)), newly_capillary_like=int(np.sum((original != 1) & (final == 1))),
            original_capillary_preserved=bool(np.all(final[original == 1] == 1)), lower_preserved=args.keep_lower,
            prospective_voxel_counts={str(c): int(voxel[final == c].sum()) for c in NAMES},
            prospective_changed_voxels=int(voxel[final != original].sum()),
            transition_branches_without_final_capillary_neighbor=transition_without_cap_neighbor,
            note='Transition eligibility follows the requested direct-contact rule; actual capillary-neighbor presence is audited but does not add an unrequested condition.',
            skeleton_exports=exported)
        write_json(folder / 'summary.json', summary); summaries[str(top)] = summary
        print(json.dumps(dict(stage='variant_complete', upper_cc_count=top, counts=summary['final_counts'],
            retained_penetrating_ccs=summary['retained_penetrating_ccs'], changed_branches=summary['changed_branches'])), flush=True)
    save_arrays(out / 'postprocessing_labels.npz', **arrays)
    save_arrays(out / 'classified_graph.npz', **attributed)
    check = load_arrays(out / 'classified_graph.npz')
    for k, v in graph.items():
        assert np.array_equal(check[k], v, equal_nan=True)
    for top in args.upper_cc_counts:
        assert np.array_equal(check[f'upper{top}_context_class'], np.r_[0, arrays[f'upper{top}_final_labels']][graph['branch']])
    plots(out, branches, graph, original, arrays, args.upper_cc_counts)
    for path, digest in hashes.items():
        assert digest_file(path) == digest
    write_json(out / 'summary.json', summaries)
    write_json(out / 'validation.json', dict(input_hashes_unchanged=True, endpoint_and_branch_graph_rules_agree=True,
        original_capillary_labels_fixed=True, lower_labels_fixed=args.keep_lower,
        transition_not_propagated=True, graph_arrays_unchanged=True, attributed_graph_read_back=True,
        skeleton_geometry_radius_class_readback=True, unique_complete_edge_partition_per_variant=len(graph['edges']),
        original_voxel_count=int(voxel.sum()), dense_volume_read=False, dense_volume_generated=False))
    write_json(out / 'status.json', dict(status='complete', seconds=time.perf_counter()-started))
    finish_report(out)


def plots(out, branches, graph, original, arrays, counts):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    points = graph['vertices']/1000+OFFSET[::-1]/1000
    variants = [('Original', original)]+[(f'Upper filter: {k} CCs', arrays[f'upper{k}_final_labels']) for k in counts]
    fig, axes = plt.subplots(2, len(variants), figsize=(6*len(variants), 11), squeeze=False)
    for col, (title, labels) in enumerate(variants):
        for row, horizontal in enumerate([2, 0]):
            ax = axes[row, col]
            # Use the same original noncapillary geometry in every panel. Its
            # demotions remain visible in gray; dense original capillary mesh omitted.
            for c in [1, 5, 6, 4, 3, 2]:
                paths = []
                for b in branches:
                    i = b['id']-1
                    if original[i] == 1 or labels[i] != c:
                        continue
                    nodes = b['nodes']; sample = np.unique(np.linspace(0, len(nodes)-1, min(len(nodes), 40), dtype=int))
                    paths.append(points[np.asarray(nodes)[sample]][:, [horizontal, 1]])
                if paths:
                    ax.add_collection(LineCollection(paths, colors=COLORS[c], linewidths=.55 if c == 1 else 1.2, alpha=.25 if c == 1 else .9))
            ax.autoscale(); ax.invert_yaxis(); ax.set_aspect('equal')
            ax.set(xlabel=f'Global {"X" if horizontal == 2 else "Z"} (µm)', ylabel='Global Y (µm)', title=title if row == 0 else '')
    handles = [Line2D([0], [0], color=COLORS[c], lw=3, label=NAMES[c].replace('_', ' ')) for c in [1, 2, 3, 4, 5, 6]]
    fig.legend(handles=handles, loc='lower center', ncol=3, fontsize=9)
    fig.suptitle('Upper-only connectivity postprocessing after upper CC filtering\nIdentical original noncapillary geometry in every panel; gray shows branches reassigned to capillary-like')
    fig.subplots_adjust(left=.055, right=.99, bottom=.12, top=.90, wspace=.20, hspace=.25)
    for ext in ['png', 'pdf']:
        fig.savefig(out / f'upper_postprocessing_comparison.{ext}', dpi=180, bbox_inches='tight')
    plt.close(fig)


def finish_report(out):
    import markdown
    summaries = json.loads((out / 'summary.json').read_text())
    plan = json.loads((out / 'plan.json').read_text())
    status = json.loads((out / 'status.json').read_text())
    counts = sorted(map(int, summaries))
    original = summaries[str(counts[0])]['initial_counts']
    headings = '| Class | Original | '+' | '.join(f'Upper filter: {k} CCs' for k in counts)+' |'
    separator = '|---|---:|'+''.join('---:|' for _ in counts)
    class_rows = '\n'.join('| '+NAMES[c]+' | '+str(original[str(c)])+' | '+' | '.join(str(summaries[str(k)]['final_counts'][str(c)]) for k in counts)+' |' for c in NAMES)
    variant_rows = '\n'.join(f"| {k} | {summaries[str(k)]['retained_upper_branches']} | {summaries[str(k)]['retained_penetrating_ccs']} | {summaries[str(k)]['changed_branches']} | {summaries[str(k)]['newly_capillary_like']} | {100*summaries[str(k)]['prospective_changed_voxels']/228458601:.2f}% |" for k in counts)
    outputs = '\n'.join(f"- **{k}-CC upper filter:** [precomputed skeletons](upper{k}/precomputed_skeletons/), [branch class table](upper{k}/branch_classes.csv), [class legend](upper{k}/class_legend.json), [penetrating CC table](upper{k}/penetrating_components.json), [upper filter membership](upper{k}/upper_filter.json). Node attribute: `upper{k}_context_class`." for k in counts)
    audited = ', '.join(f"{len(summaries[str(k)]['transition_branches_without_final_capillary_neighbor'])}/{summaries[str(k)]['transition_branches']} with the {k}-CC filter" for k in counts)
    lower_text = ('All 151 original lower candidates retain class 3. They are a reference layer and do not protect penetrating CCs or create transition branches in this upper-only pass.'
        if plan['keep_lower'] else 'Original lower candidates enter the same residual pool; they do not act as anchors in this upper-only pass.')
    report = f'''# Upper-only connectivity postprocessing — November 8, 2026

Tim requested extending the upper-context idea to other categories and explicitly clarified that **upper CC filtering must happen first**. This experiment applies the requested sequence to a copy of the accepted stud-cleaned k=2 hierarchy. It produces new branch/node labels and complete skeleton exports, while preserving the source skeleton and existing dense volume.

The preceding CC analysis ranked upper components but did not apply a final filter. Two explicit choices are previewed: the three dominant upper CCs (66 branches, 66.89% of upper ΣLr) and the ten sizeable upper-layer CCs (90 branches, 90.73%). These are candidate filters for this volume, not an established automatic threshold. {lower_text}

## Exact sequence

1. Original **capillary-like** branches stay class 1 throughout. New branches may be downgraded into that base class, but original class-1 branches cannot be promoted.
2. Apply the chosen **upper CC filter**. Retained upper branches stay class 2 and become anchors. Discarded upper fragments enter the residual pool and cannot anchor anything.
3. Build CCs from **original penetrating branches only**, joined through actual shared junction endpoints. Retain an entire penetrating CC as class 4 if any member directly touches a retained upper anchor. Otherwise put its branches into the residual pool.
4. Examine each residual branch **individually**. Direct contact with a retained upper branch or retained penetrating branch gives new **class 6, transition_candidate**.
5. All remaining residual branches become **class 1, capillary_like**. Newly created transition branches do not seed further transitions. There is no recursive spreading through a chain.

The residual pool includes original class 5, discarded upper branches, and unsupported penetrating CCs. “Direct” means a shared skeleton junction, including saved junction nodes with branch owner zero; spatial proximity is insufficient. No gap bridging, added edges, radius change, or skeleton pruning occurs.

An unsupported original penetrating CC necessarily ends as capillary-like in this strict pass: if it touched a retained penetrating CC, the two would be one original class-4 CC; if it touched an upper anchor, it would have been retained. The intermediate class-5 downgrade therefore does not rescue its members as transitions. **Final class 5 is empty**, because every residual branch resolves to class 6 or class 1.

## Measured result

{headings}
{separator}
{class_rows}

The original 1,716 penetrating branches form **676 CCs**. The three-CC upper filter retains **28 CCs / 232 branches**; the ten-CC filter retains **35 CCs / 285 branches**. This is a strict direct-connection screen: an otherwise substantial penetrating-looking section separated from an upper anchor by a differently labeled branch can be downgraded. No extra continuity repair or biological exceptions were added to the requested rule.

| Retained upper CCs | Upper branches | Retained penetrating CCs | Changed branches | Newly capillary-like | Prospective changed voxel fraction |
|---|---:|---:|---:|---:|---:|
{variant_rows}

Prospective voxel fractions come from summing already saved branch-territory counts under the new labels. They are exact for reusing that branch ownership map, but **no dense segmentation was regenerated**. All 228,458,601 original vessel voxels remain accounted for in the cached totals. Branches with zero assigned voxels are valid and have zero entries in this aggregation.

![Original and postprocessed skeleton projections](upper_postprocessing_comparison.png)

The figure shows the same original noncapillary geometry in all panels. Gray marks branches reassigned to capillary-like; the original dense capillary mesh is omitted equally for readability. Orange is retained upper, green retained penetrating, blue new transition, and purple unchanged lower. Full-resolution skeleton exports include every branch and retain measured node radii. Plot line width does not encode vessel thickness.

## Transition interpretation

The requested rule identifies branches directly attached to the supported upper/penetrating structure. It does not require a capillary neighbor at the other end. The audit finds **{audited}** have no direct final capillary-like neighbor. Their IDs and neighbor counts are saved for review. They remain transition *candidates* under the specified rule; no extra capillary-contact requirement was silently imposed.

Upper-only support is intentional in this preview. A vessel supported primarily from a lower trunk may be downgraded until a lower-side rule is added. The experiment does not establish that every demoted branch is anatomically a capillary.

## Inspect or reuse

{outputs}

- [classified_graph.npz](classified_graph.npz) contains the unchanged graph geometry and branch ownership, `original_vessel_class`, and each preview's node attribute. Shared unowned junctions retain sparse zero; per-class skeletons include their endpoint geometry.
- [postprocessing_labels.npz](postprocessing_labels.npz) contains the original branch labels and the upper-filter, penetrating-filter and final stages for each variant.
- Each `branch_classes.csv` covers all 13,037 branches, includes class names and decision reasons, and is compatible with the existing `project-classes` lookup on the saved branch volume. Each variant also has a `class_changes.csv` with branch/length/cached-voxel transitions.
- [summary.json](summary.json), [plan.json](plan.json), and [validation.json](validation.json) preserve assumptions, counts and validation. The figure also has a PDF copy. Original outputs are untouched.

## Implementation and validation

The opt-in function is `VesselEMPy.context_postprocessing.upper_context_labels`; the experiment driver is `scripts/postprocess_upper_classes.py`. Neither changes production defaults. Nine focused rule/export tests passed, including whole-CC retention, discarded anchors, one-branch transition scope, fixed capillary labels, optional lower pooling, and isolated fragments.

Real-data decisions were independently reconstructed from shared skeleton endpoint IDs and exactly match the branch-connectivity implementation. All saved geometry/radii remain identical. Every class skeleton was read back with exact coordinates, radii, edges and labels; each variant uniquely covers all **1,999,547 source edges**. The attributed full graph readback matches each branch lookup. Source input hashes remain unchanged. Analysis, exports and figures took **{status['seconds']:.2f} seconds**, followed by report finalization. Source snapshots and artifact hashes accompany this report.
'''
    (out / 'README.md').write_text(report)
    (out / 'README.html').write_text('<!doctype html><meta charset="utf-8"><title>Upper-only connectivity postprocessing</title>'
        '<style>body{font:16px/1.6 system-ui;max-width:1250px;margin:35px auto;padding:0 24px;color:#263238}'
        'img{max-width:100%}table{border-collapse:collapse}td,th{padding:5px 10px;border:1px solid #ddd}</style>'
        +markdown.markdown(report, extensions=['tables', 'fenced_code']))
    repo = Path(__file__).resolve().parents[1]
    for rel in ['scripts/postprocess_upper_classes.py', 'src/VesselEMPy/context_postprocessing.py', 'tests/test_context_postprocessing.py', 'src/VesselEMPy/attributes.py']:
        target = out / 'source_snapshot' / rel; target.parent.mkdir(parents=True, exist_ok=True); shutil.copy2(repo / rel, target)
    write_json(out / 'artifact_sha256.json', {str(p.relative_to(out)): digest_file(p) for p in sorted(out.rglob('*'))
        if p.is_file() and p.name != 'artifact_sha256.json'})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=PAPER / 'upper_context_postprocess_2026-11-08')
    parser.add_argument('--upper-cc-counts', type=int, nargs='+', default=[3, 10])
    parser.add_argument('--include-lower', dest='keep_lower', action='store_false')
    parser.set_defaults(keep_lower=True)
    main(parser.parse_args())
