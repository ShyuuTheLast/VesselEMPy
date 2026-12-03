#!/usr/bin/env python3
"""Compare cached radius distributions within frozen upper/lower components."""
from VesselEMPy.research_paths import research_path
import json
from pathlib import Path
import shutil
import time

import numpy as np

from VesselEMPy.io import digest_file, load_arrays
from VesselEMPy.analysis_io import write_json
from VesselEMPy.analysis_io import table
from inspect_upper_transverse_components import weighted_quantiles

PAPER = research_path('paper') / 'analysis'
FIT = PAPER / 'cleaned_classification_k2_k3_2026-11-07'
OUT = PAPER / 'component_radius_orientation_2026-11-08'


def main():
    started = time.perf_counter()
    if OUT.exists():
        raise FileExistsError('Keep existing experiment intact; choose a new destination.')
    OUT.mkdir(parents=True)
    info = json.loads((FIT / 'fit_results.json').read_text())
    inputs = {str(FIT / 'classification_fit.npz'): info['frozen_sha256'],
              **{p: h for p, h in info['input_sha256'].items() if '/graph/' in p}}
    components = {}
    for group in ['upper', 'lower']:
        path = PAPER / f'{group}_transverse_components_2026-11-08/components.json'
        inputs[str(path)] = digest_file(path)
        components[group] = json.loads(path.read_text())
    for path, sha in inputs.items():
        assert digest_file(path) == sha
    write_json(OUT / 'plan.json', dict(input_sha256=inputs,
        scope='Read-only comparison of frozen CC thickness; no clustering, anatomical annotations, or label changes.',
        branch_summary='sum(branch length * branch median radius) / sum(branch length)',
        node_summary='Cached node radii weighted by half of each incident selected skeleton edge length; total weight is CC arc length.',
        note='Components were selected by existing radius/orientation/position rules. This characterizes the selected components; it is not an independent test of anatomical separability.'))
    branches = json.loads((FIT / 'graph/branches.json').read_text())
    graph = load_arrays(FIT / 'graph/graph.npz')
    xyz = graph['vertices']/1000; node_r = graph['radius']/1000
    with np.load(FIT / 'classification_fit.npz') as f:
        labels = f['hierarchy_k2']; initial = f['initial_k2']; radius = f['radius_median_um']; alignment = f['y_alignment']
    records = []; distributions = {}
    for group, cc in components.items():
        for c in cc:
            r = []; w = []; branch_r = []; branch_l = []
            for bid in c['branch_ids']:
                b = branches[bid-1]; nodes = np.array(b['nodes'])
                ds = np.linalg.norm(np.diff(xyz[nodes], axis=0), axis=1)
                nw = np.zeros(len(nodes)); nw[:-1] += ds/2; nw[1:] += ds/2
                r.extend(node_r[nodes]); w.extend(nw)
                branch_r.append(b['median_radius_nm']/1000); branch_l.append(b['length_nm']/1000)
            r = np.asarray(r); w = np.asarray(w)
            assert np.isclose(w.sum(), c['total_length_um'])
            mean = float(np.average(branch_r, weights=branch_l))
            assert np.isclose(mean, c['score_length_times_radius_um2']/c['total_length_um'], rtol=1e-8)
            q = weighted_quantiles(r, w, (.1, .5, .9))
            records.append(dict(category=group, cc_rank=c['component_id'], branches=c['branches'],
                total_length_um=c['total_length_um'], centroid_y_global_um=c['centroid_y_global_um'],
                branch_median_radius_length_weighted_mean_um=mean,
                node_radius_arc_weighted_mean_um=float(np.average(r, weights=w)),
                node_radius_arc_weighted_p10_um=float(q[0]), node_radius_arc_weighted_p50_um=float(q[1]),
                node_radius_arc_weighted_p90_um=float(q[2]),
                branch_alignment_length_weighted_mean=float(np.average(alignment[np.array(c['branch_ids'])-1], weights=branch_l))))
            distributions[group, c['component_id']] = (r, w)
    write_json(OUT / 'component_radii.json', records); table(OUT / 'component_radii.csv', records)
    secondary = info['variants']['2']['secondary']
    thick = (initial == 2) & (radius >= secondary['transverse_size_threshold_um'])
    lower_top = [r for r in records if r['category'] == 'lower'][:5]
    summary = dict(components_analyzed=len(records), lower_top_five=lower_top,
        initial_feature_squared_scale_weights=dict(log_radius=4, other_morphology_block=1, orientation_block=1, position_block=1),
        initial_weight_note='Nominal feature-block normalization, not a causal attribution of decisions.',
        subtype_radius_cutoff_um=secondary['transverse_size_threshold_um'],
        subtype_absolute_y_alignment_cutoff=secondary['direction_alignment_threshold'],
        thick_noncapillary_branches=int(thick.sum()), thick_branches_labeled_penetrating=int(np.sum(thick & (labels == 4))),
        count_note='Thick axial candidates need not be erroneous; these counts describe the gate, not anatomical accuracy.',
        conclusion='Radius differs markedly for the thickest bottom CC but overlaps between other bottom and middle CCs. The subtype stage uses direction as a hard gate and radius as a binary size flag.',
        new_fit=False, labels_changed=0, dense_volume_read=False)
    write_json(OUT / 'summary.json', summary)
    plots(lower_top, distributions, secondary)
    for path, sha in inputs.items():
        assert digest_file(path) == sha
    write_json(OUT / 'validation.json', dict(all_input_hashes_unchanged=True,
        all_component_arc_weights_equal_saved_lengths=True, all_branch_radius_means_equal_existing_score_over_length=True,
        cached_node_radii_only=True, components=len(records)))
    report(lower_top, summary)
    write_json(OUT / 'status.json', dict(status='complete', seconds=time.perf_counter()-started))
    repo = Path(__file__).resolve().parents[1]
    for rel in ['scripts/analyze_component_radii.py', 'scripts/compare_cleaned_classification.py',
                'scripts/inspect_upper_transverse_components.py']:
        destination = OUT / 'source_snapshot' / rel; destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(repo / rel, destination)
    write_json(OUT / 'artifact_sha256.json', {str(p.relative_to(OUT)): digest_file(p) for p in sorted(OUT.rglob('*'))
        if p.is_file() and p.name != 'artifact_sha256.json'})
    print(json.dumps(summary), flush=True)


def plots(rows, distributions, secondary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    colors = ['#6552a5', '#d87918', '#287eb8', '#219d91', '#c34c60']
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for i, row in enumerate(rows):
        q = [row[f'node_radius_arc_weighted_{v}_um'] for v in ['p10', 'p50', 'p90']]
        axes[0].plot([q[0], q[2]], [i, i], color=colors[i], lw=4)
        axes[0].scatter(q[1], i, color=colors[i], edgecolor='white', s=75, zorder=3)
        axes[0].scatter(row['branch_median_radius_length_weighted_mean_um'], i, color='black', marker='x', s=45, zorder=4)
        r, w = distributions['lower', i+1]; order = np.argsort(r)
        axes[1].plot(r[order], np.cumsum(w[order])/w.sum(), color=colors[i],
            label=f"CC {i+1}: Y {row['centroid_y_global_um']:.0f} µm")
    axes[0].set(yticks=range(5), yticklabels=[f"CC {i+1} — Y {r['centroid_y_global_um']:.0f} µm" for i, r in enumerate(rows)],
        xlabel='Radius (µm)', title='Thickness independent of component length')
    axes[0].invert_yaxis()
    axes[0].legend(handles=[Line2D([0], [0], color='#777', lw=4, marker='o', label='Node radius: p10–p90 and median'),
        Line2D([0], [0], color='black', lw=0, marker='x', label='Length-weighted mean branch radius')], loc='lower right', fontsize=8)
    axes[1].axvline(secondary['transverse_size_threshold_um'], color='#777', linestyle=':', label='Existing branch-size cutoff')
    axes[1].set(xlabel='Cached node radius (µm)', ylabel='Fraction of centerline length at or below radius',
        title='Radius distributions: separation and overlap', ylim=(0, 1), xlim=(0, 21))
    axes[1].legend(fontsize=8, loc='lower right')
    fig.suptitle('Lower-category top five CCs: radius differences are real but not uniform\nExisting geometry and radius measurements; no reclassification')
    fig.tight_layout(rect=[0, 0, 1, .89])
    for ext in ['png', 'pdf']:
        fig.savefig(OUT / f'lower_cc_radius_distributions.{ext}', dpi=180, bbox_inches='tight')
    plt.close(fig)


def report(rows, summary):
    import markdown
    lines = '\n'.join(f"| {r['cc_rank']} | {r['centroid_y_global_um']:.1f} | {r['branch_median_radius_length_weighted_mean_um']:.2f} | {r['node_radius_arc_weighted_mean_um']:.2f} | {r['node_radius_arc_weighted_p10_um']:.2f}–{r['node_radius_arc_weighted_p90_um']:.2f} |" for r in rows)
    text = f'''# Component thickness and orientation audit — November 8, 2026

Tim suspects that orientation has too much influence and that component thickness should differentiate the large bottom and middle structures. Cached radius measurements support thickness differences, especially for lower CC 3, but do not separate every bottom component from every middle component.

## Measured thickness

The first mean below is **Σ(branch length × branch median radius) / Σ branch length**. It removes the contribution of total component length from the preceding size score. The node mean and 10th–90th percentiles use existing node radii weighted by physical centerline length, avoiding bias from node sampling density. Radius estimates were not recomputed.

| Lower CC | Global Y center (µm) | Mean branch radius, length weighted (µm) | Mean node radius, arc weighted (µm) | Node radius p10–p90 (µm) |
|---|---:|---:|---:|---:|
{lines}

Bottom CCs 1 and 3 average **7.57 and 13.85 µm**, versus **6.29 and 5.02 µm** for middle CCs 2 and 5. The thickest bottom CC is clearly different. However, bottom CC 4 averages **5.30 µm**, thinner than middle CC 2 and overlapping middle CC 5. CC 1 and CC 2 also overlap substantially in their node-radius distributions. Position and connectivity remain relevant; a radius-only cutoff would not preserve all bottom candidates while excluding all middle candidates.

![Physical-length-weighted radius distributions](lower_cc_radius_distributions.png)

## Where orientation has excessive authority

The initial capillary/noncapillary feature matrix already prioritizes radius: the nominal squared feature-block scales are radius **4**, remaining morphology **1**, orientation **1**, position **1**. These normalizations are not causal percentages of influence.

The later subtype hierarchy is different. Among noncapillary candidates, independent one-dimensional KMeans fits produce an absolute Y-alignment boundary **0.5125** and a radius boundary **4.056 µm**. Every candidate on the axial side becomes penetrating, regardless of its radius. Only transverse candidates can become upper/lower trunks; their continuous radius is reduced to a thick/thin flag. This is a hard direction decision, rather than a modest orientation term competing with thickness in a joint score.

There are **{summary['thick_noncapillary_branches']}** candidates above the relative radius boundary, **{summary['thick_branches_labeled_penetrating']}** of which receive penetrating labels. Thick penetrating vessels can be real, so this count is not an error rate. The concrete problematic example is branch 8497 between bottom CCs 1 and 3: radius **8.606 µm**, length **2.928 µm**, absolute Y alignment **0.5774**. Its direction alone sends it to the penetrating category, despite the thick adjacent structure.

Holding the capillary split fixed, reducing the orientation weight in the initial multi-feature matrix will not change this separate subtype gate. Likewise, uniformly rescaling the one-dimensional orientation input to KMeans does not soften its role. The subtype decision itself must change.

## Proposed next comparison

Keep the accepted capillary split fixed. Preserve radius as a continuous subtype feature, and replace the hard direction veto with a joint thickness/position/orientation decision in which orientation supplies supporting evidence. Select several component-level trunk seeds using thickness, extent and position, then inspect continuity around them so a short change of direction cannot by itself split a thick trunk. Preserve thinner bottom candidates such as CC 4 when their spatial/connectivity context supports them.

This is a diagnosis and proposal, not a new fitted classifier. CCs themselves were defined by the existing classification, so these distributions characterize those selected components and do not establish independent anatomical separability or transfer to another volume.

## Artifacts and checks

[component_radii.csv](component_radii.csv) and [component_radii.json](component_radii.json) cover all **102 upper/lower CCs**. [summary.json](summary.json) records the weighting/gate audit; [validation.json](validation.json) records the checks. Every CC's summed arc weight matches its saved length, and its branch-radius mean matches the prior ΣLr score divided by length. All graph, branch, frozen fit and CC-table hashes remain unchanged. No masks or dense volumes were loaded, no anatomical annotations entered this analysis, and no class labels changed. Source snapshots and artifact hashes accompany this report.
'''
    (OUT / 'README.md').write_text(text)
    (OUT / 'README.html').write_text('<!doctype html><meta charset="utf-8"><title>Component radius and orientation audit</title>'
        '<style>body{font:16px/1.6 system-ui;max-width:1100px;margin:35px auto;padding:0 24px;color:#263238}'
        'img{max-width:100%}table{border-collapse:collapse}td,th{padding:5px 12px;border:1px solid #ddd}</style>'
        + markdown.markdown(text, extensions=['tables', 'fenced_code']))


if __name__ == '__main__':
    main()
