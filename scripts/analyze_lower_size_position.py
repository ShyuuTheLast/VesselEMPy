"""Compare lower-component sum(length * branch radius) with saved XYZ centroids."""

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

from VesselEMPy.io import digest_file, write_json

ROOT = research_path('analysis')
OUT = ROOT / 'lower_Lr_position_2026-11-08'
COLORS = {1: '#6552a5', 2: '#d87918', 3: '#287eb8', 4: '#219d91', 5: '#c34c60'}


def read_csv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def correlations(rows):
    score = np.array([r['score_Lr_um2'] for r in rows])
    answer = {}
    for axis in 'xyz':
        position = np.array([r[f'centroid_{axis}_um'] for r in rows])
        answer[axis] = dict(
            pearson_r=float(pearsonr(score, position).statistic),
            spearman_rho=float(spearmanr(score, position).statistic),
            log10_score_pearson_r=float(pearsonr(np.log10(score), position).statistic),
        )
    return answer


def plot(rows, stats):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout='constrained')
    for ax, logarithmic in zip(axes, [False, True]):
        for row in rows:
            cc = row['component_id']
            x, y = row['centroid_y_um'], row['score_Lr_um2']
            color = COLORS.get(cc, '#9ba9ae')
            ax.scatter(x, y, s=65 if cc <= 5 else 30, color=color,
                       edgecolor='white', linewidth=.5, zorder=3)
            if cc <= 5:
                ax.annotate(f'CC {cc}', (x, y), xytext=(7, 5),
                            textcoords='offset points', color=color, weight='bold')
        if logarithmic:
            ax.set_yscale('log')
        else:
            ax.set_ylim(bottom=0)
        ax.set_xlabel('CC centerline centroid Y (µm); larger Y is toward bottom')
        ax.set_ylabel('Sum of branch length × branch median radius (µm²)')
        c = stats['all54']['correlations']['y']
        ax.set_title(f"{'Logarithmic' if logarithmic else 'Linear'} size axis\n"
                     + (f"Pearson r for log₁₀(size) = {c['log10_score_pearson_r']:.2f}"
                        if logarithmic else f"Pearson r for size = {c['pearson_r']:.2f}"))
        ax.grid(alpha=.16)
        ax.spines[['top', 'right']].set_visible(False)
    fig.suptitle('54 lower-category CCs: component size versus position\n'
                 f"Each CC has equal statistical weight; Spearman ρ = {c['spearman_rho']:.2f}")
    for ext in ['png', 'pdf']:
        fig.savefig(OUT / f'size_vs_y.{ext}', dpi=180)
    plt.close(fig)


def report(rows, stats):
    table = '\n'.join(
        f"| {axis.upper()} | {c['pearson_r']:+.3f} | {c['spearman_rho']:+.3f} | {c['log10_score_pearson_r']:+.3f} |"
        for axis, c in stats['all54']['correlations'].items())
    sensitivities = []
    for key, label in [('all54', 'All 54 CCs'), ('without_CC1', 'Without largest CC 1'),
                       ('largest10', 'Largest 10 by ΣLr'), ('longest10', '10 longest')]:
        c = stats[key]['correlations']['y']
        sensitivities.append(
            f"| {label} | {stats[key]['n']} | {c['pearson_r']:+.3f} | {c['spearman_rho']:+.3f} |")
    examples = '\n'.join(
        f"| {r['component_id']} | {r['centroid_y_um']:.1f} | {r['length_um']:.1f} | "
        f"{r['length_weighted_branch_radius_um']:.2f} | {r['score_Lr_um2']:.0f} | {100*r['score_fraction']:.2f}% |"
        for r in rows[:5])
    text = f'''# Lower-component size proxy versus position — November 8, 2026

**Component size shows a modest tendency to increase toward the bottom, but
size alone does not separate the substantial middle components from the bottom
ones.** All 54 lower CCs have Y Pearson r = +0.345 and Spearman rho = +0.197.
This is a clearer overall Y association than the preceding mean-node-radius
analysis (arc-weighted node-radius r = +0.029).

## Definition and inputs

For each existing lower-category connected component:

`S(CC) = sum over its branches of [branch arc length × branch median node EDT radius]`

This is exactly the **ΣLr size proxy used to rank the upper and lower CCs**.
It combines total centerline extent and thickness. Units are µm², so it is a
size proxy rather than a physical volume in µm³. No squared-radius or dense-volume
estimate is substituted for the user's requested calculation.

Branch lengths and radii come from the saved branch_components.csv. Each score
is independently resummed and compared against the prior CC table. Positions
are the saved arc-length-weighted centerline centroids from the previous
node-radius analysis; position has no radius weighting. Larger Y is toward the
bottom of this visualization. Every CC receives one equal vote in correlations.

Only small CSVs are read. The 151 lower branches remain the same 54 CCs in the
accepted upper10 classification. No dense volume, graph or node array is loaded;
no geometry, radii or labels are changed.

## All 54 components

| Position axis | Pearson r, raw ΣLr | Spearman rho | Pearson r, log10(ΣLr) |
|---|---:|---:|---:|
{table}

The linear size statistic gives the largest CC substantial influence. The
logarithmic view exposes the many smaller CCs; Spearman measures rank association.
X and Z show little overall association with the component-size proxy.

![Component size versus Y, linear and logarithmic size axes](size_vs_y.png)

## Y sensitivity

| Population | CCs | Pearson r | Spearman rho |
|---|---:|---:|---:|
{chr(10).join(sensitivities)}

Removing the largest CC weakens the overall association. Restricting to larger
or longer components strengthens it, but these are descriptive selected subsets,
not independent confirmation or a validated anatomical classification. All
leave-one-out XYZ correlations are provided in summary.json.

## Concrete components

The radius column below is the length-weighted mean of branch medians, so
`CC total length × that radius` equals the summed branch score. It is a different
radius summary from the preceding unique-node mean analysis.

| CC | Centerline Y (µm) | Total length (µm) | Length-weighted branch radius (µm) | ΣLr (µm²) | Share of lower ΣLr |
|---|---:|---:|---:|---:|---:|
{examples}

Bottom CC 1 is dominant. However, middle CC 2 has a higher score than bottom
CCs 3 and 4; middle CC 5 is close to bottom CC 4. A single size threshold cannot
keep bottom CC 4 while rejecting middle CC 2. Size can help remove small fragments,
but position and/or connectivity is still needed to distinguish these substantial
middle components. No new lower selection or cutoff has been applied.

## Files and reproducibility

- [Per-component table](components.csv)
- [Correlation statistics and leave-one-out results](summary.json)
- [Source paths, hashes and measurement plan](plan.json)
- [Verification](validation.json)
- [PDF figure](size_vs_y.pdf)
- [Analysis source](analyze_lower_size_position.py)
- [Previous node-radius comparison](../lower_radius_position_2026-11-08/README.html)

These correlations describe selected components within this single network;
they are not independent biological replicates or classification accuracy scores.
'''
    (OUT / 'README.md').write_text(text)
    import markdown
    body = markdown.markdown(text, extensions=['tables'])
    (OUT / 'README.html').write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        '<title>Lower component size versus position</title>'
        '<style>body{font:16px/1.6 system-ui;max-width:1050px;margin:40px auto;padding:0 20px;'
        'color:#263238}img{max-width:100%}table{border-collapse:collapse}td,th{padding:7px 13px;'
        'border-bottom:1px solid #ccd5d8;text-align:left}code{background:#edf1f3;padding:2px 5px}'
        'a{color:#176396}</style><body>' + body + '</body></html>')


def main():
    started = time.perf_counter()
    OUT.mkdir(exist_ok=False)
    paths = dict(
        branch_measurements=ROOT / 'lower_transverse_components_2026-11-08/branch_components.csv',
        component_positions=ROOT / 'lower_radius_position_2026-11-08/components.csv',
        accepted_classes=ROOT / 'upper_context_volumes_2026-11-08/upper10/branch_classes.csv',
    )
    hashes = {str(p): digest_file(p) for p in paths.values()}
    write_json(OUT / 'plan.json', dict(
        scope='All 54 unchanged lower CCs; requested skeleton-only length-times-radius size proxy.',
        score='sum(branch arc length um * branch median node EDT radius um)',
        position='Prior verified arc-length-weighted centerline XYZ centroid; no radius weights.',
        correlations='Equal CC weight; Pearson raw and log10 score; Spearman rank correlation.',
        sensitivity=['omit largest CC1', 'largest10 by score', 'longest10', 'all leave-one-out'],
        input_sha256=hashes, dense_volume_read=False, labels_changed=False))
    branches = read_csv(paths['branch_measurements'])
    positions = read_csv(paths['component_positions'])
    classes = {int(r['branch_id']): int(r['class_id']) for r in read_csv(paths['accepted_classes'])}
    assert len(branches) == 151 and len(positions) == 54
    assert len({r['branch_id'] for r in branches}) == len(branches)
    assert {int(r['branch_id']) for r in branches} == {b for b, c in classes.items() if c == 3}
    rows = []
    score_errors, length_errors = [], []
    for p in positions:
        cc = int(p['component_id'])
        members = [b for b in branches if int(b['component_id']) == cc]
        assert len(members) == int(p['branches'])
        length = sum(float(b['length_um']) for b in members)
        score = sum(float(b['length_um']) * float(b['radius_median_um']) for b in members)
        assert score > 0 and length > 0
        assert np.isclose(score, float(p['size_score_Lr_um2']), rtol=1e-12, atol=1e-9)
        assert np.isclose(length, float(p['length_um']), rtol=1e-12, atol=1e-9)
        score_errors.append(abs(score - float(p['size_score_Lr_um2'])))
        length_errors.append(abs(length - float(p['length_um'])))
        rows.append(dict(component_id=cc, branches=len(members), length_um=length,
                         length_weighted_branch_radius_um=score/length, score_Lr_um2=score,
                         **{f'centroid_{a}_um': float(p[f'centerline_centroid_{a}_um']) for a in 'xyz'}))
    rows.sort(key=lambda r: r['component_id'])
    assert [r['component_id'] for r in sorted(rows, key=lambda r: -r['score_Lr_um2'])] == list(range(1, 55))
    total = sum(r['score_Lr_um2'] for r in rows)
    for row in rows:
        row['score_fraction'] = row['score_Lr_um2'] / total
    groups = dict(all54=rows, without_CC1=rows[1:], largest10=rows[:10],
                  longest10=sorted(rows, key=lambda r: -r['length_um'])[:10])
    stats = {name: dict(n=len(group), component_ids=[r['component_id'] for r in group],
                       correlations=correlations(group)) for name, group in groups.items()}
    loo = [dict(excluded_component_id=r['component_id'],
                correlations=correlations([other for other in rows if other != r])) for r in rows]
    with (OUT / 'components.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    write_json(OUT / 'summary.json', dict(groups=stats, leave_one_out=loo, total_score_um2=total,
                                        dense_volume_read=False, labels_changed=False))
    plot(rows, stats)
    report(rows, stats)
    assert hashes == {str(p): digest_file(p) for p in paths.values()}
    write_json(OUT / 'validation.json', dict(
        input_hashes_unchanged=True, branch_ids_unique=True,
        selected_branches_exactly_match_accepted_lower_class=True,
        all_CC_branch_counts_match=True, score_rank_unchanged=True,
        max_score_reconstruction_error_um2=max(score_errors),
        max_length_reconstruction_error_um=max(length_errors),
        branch_count=len(branches), component_count=len(rows),
        dense_volume_read=False, labels_changed=False))
    write_json(OUT / 'status.json', dict(status='complete', seconds=time.perf_counter()-started))
    shutil.copy2(__file__, OUT / Path(__file__).name)
    write_json(OUT / 'artifact_sha256.json', {
        p.name: digest_file(p) for p in OUT.iterdir() if p.is_file() and p.name != 'artifact_sha256.json'})
    print(json.dumps(stats, indent=2), flush=True)


if __name__ == '__main__':
    main()
