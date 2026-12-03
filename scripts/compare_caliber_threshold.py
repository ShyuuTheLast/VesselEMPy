"""Compare saved, original two-class caliber labels with a fixed radius cutoff.

This is a saved-graph analysis, not a skeletonization or dense projection run.
The threshold is a comparison rule, not biological ground truth. For Ji et al.
(2021), use the default 3.5 um branch-median radius cutoff (7 um diameter).
"""
import argparse
import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np


def fingerprint(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def compare(branches, metrics, threshold_um):
    ids = np.array([b['id'] for b in branches], dtype=np.int64)
    radius = np.array([b['median_radius_nm'] for b in branches]) / 1000
    length = np.array([b['length_nm'] for b in branches]) / 1e6
    original = np.array([b['caliber_class'] for b in branches], dtype=np.int64)
    centers = np.array(metrics['caliber_centers_nm']) / 1000
    if len(ids) != len(set(ids.tolist())) or not np.all(ids > 0):
        raise ValueError('Branch IDs must be positive and unique')
    if set(original.tolist()) != {1, 2} or len(centers) != 2 or centers[0] >= centers[1]:
        raise ValueError('Expected two ordered, original caliber classes')
    if not np.isfinite(threshold_um) or threshold_um <= 0:
        raise ValueError('Radius threshold must be positive and finite')
    if not np.isfinite(radius).all() or not np.isfinite(length).all() or (radius < 0).any() or (length < 0).any():
        raise ValueError('Invalid saved radius or length')
    if len(ids) != metrics['branches'] or not np.isclose(length.sum() * 1e6, metrics['total_length_nm']):
        raise ValueError('Branch table and run metrics do not agree')
    # Verify the saved KMeans partition without fitting a new model. At an exact
    # midpoint either cluster can win a tie; only strict inequalities are checked.
    midpoint = float(centers.mean())
    if ((radius < midpoint) & (original != 1)).any() or ((radius > midpoint) & (original != 2)).any():
        raise ValueError('Saved labels disagree with their KMeans centers')
    threshold = np.where(radius <= threshold_um, 1, 2)
    code = (original - 1) * 2 + threshold - 1
    counts = np.bincount(code, minlength=4).reshape(2, 2)
    lengths = np.bincount(code, weights=length, minlength=4).reshape(2, 2)
    disagreement = original != threshold
    overlap = {}
    for label, name in [(1, 'smaller_vs_threshold_capillary'), (2, 'larger_vs_threshold_noncapillary')]:
        a, b = original == label, threshold == label
        union = (a | b).sum()
        overlap[name] = {
            'kmeans_branches': int(a.sum()), 'threshold_branches': int(b.sum()),
            'intersection_branches': int((a & b).sum()),
            'jaccard': float((a & b).sum() / union) if union else None,
        }
    summary = {
        'branches': len(ids), 'total_length_mm': float(length.sum()),
        'radius_threshold_um': threshold_um, 'equivalent_diameter_threshold_um': 2 * threshold_um,
        'threshold_rule': 'class 1: median radius <= threshold; class 2: median radius > threshold',
        'kmeans_centers_radius_um': centers.tolist(), 'kmeans_midpoint_radius_um': midpoint,
        'rows': ['KMeans smaller (1)', 'KMeans larger (2)'],
        'columns': ['Threshold capillary-sized (1)', 'Threshold noncapillary-sized (2)'],
        'confusion_branch_counts': counts.tolist(), 'confusion_length_mm': lengths.tolist(),
        'branch_agreement_fraction': float((~disagreement).mean()),
        'length_agreement_fraction': float(length[~disagreement].sum() / length.sum()),
        'disagreement_branches': int(disagreement.sum()),
        'disagreement_length_mm': float(length[disagreement].sum()),
        'disagreement_radius_range_um': [float(radius[disagreement].min()), float(radius[disagreement].max())] if disagreement.any() else None,
        'overlap': overlap,
        'projection_relabelled_branches': sum(b.get('segmentation_class', b['caliber_class']) != b['caliber_class'] for b in branches),
        'interpretation': 'Agreement between two size rules on identical saved branches; not anatomical accuracy or dense-voxel overlap. Uses original caliber_class, before projection corrections.',
        'reference': 'https://doi.org/10.1016/j.neuron.2021.02.006',
        'transfer_limit': 'Ji et al. used calibrated fluorescence-derived radii. Applying their numerical cutoff to our EM EDT medians is a rule comparison, not a reproduction of their measured radii.',
    }
    return summary, ids, radius, length, original, threshold


def write_tables(destination, branches, ids, radius, length, original, threshold, vertices):
    fields = ['branch_id', 'median_radius_um', 'twice_median_radius_um', 'length_um',
              'kmeans_class', 'threshold_class', 'agreement', 'saved_segmentation_class',
              'center_z_um', 'center_y_um', 'center_x_um', 'node_count']
    rows = []
    for i, branch in enumerate(branches):
        points = vertices[branch['nodes']] / 1000
        center = points.mean(axis=0)
        rows.append(dict(zip(fields, [int(ids[i]), float(radius[i]), float(2 * radius[i]),
            float(length[i] * 1000), int(original[i]), int(threshold[i]), bool(original[i] == threshold[i]),
            branch.get('segmentation_class', branch['caliber_class']), *center.tolist(), len(branch['nodes'])])))
    for name, selected in [('branches.csv', rows), ('disagreements.csv', sorted(
            [row for row in rows if not row['agreement']], key=lambda row: row['length_um'], reverse=True))]:
        with (destination / name).open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(selected)


def plot(destination, summary, branches, radius, original, threshold, vertices):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.colors import LogNorm

    plt.rcParams.update({'font.size': 9, 'pdf.fonttype': 42})
    fig = plt.figure(figsize=(13.5, 8.3), layout='constrained')
    grid = fig.add_gridspec(2, 6, height_ratios=(0.8, 1.3))
    ax = fig.add_subplot(grid[0, :3])
    bins = np.linspace(0, max(16, radius.max() + 0.1), 85)
    ax.hist([radius[original == 1], radius[original == 2]], bins=bins, stacked=True,
            color=['#3b82b4', '#df732d'], label=['KMeans smaller', 'KMeans larger'])
    ax.axvline(summary['radius_threshold_um'], color='#9b3192', linewidth=1.5,
               label=f"Fixed cutoff {summary['radius_threshold_um']:g} µm")
    ax.axvline(summary['kmeans_midpoint_radius_um'], color='#333333', linestyle='--',
               label=f"KMeans boundary {summary['kmeans_midpoint_radius_um']:.3f} µm")
    ax.set(xlabel='Branch median radius (µm)', ylabel='Branch count (log scale)', yscale='log',
           title='Same branch measurements; different classification rules')
    ax.legend(fontsize=8)
    matrix = np.asarray(summary['confusion_branch_counts'])
    length = np.asarray(summary['confusion_length_mm'])
    ax = fig.add_subplot(grid[0, 3:])
    ax.imshow(np.maximum(matrix, 1), cmap='Blues', norm=LogNorm(vmin=1, vmax=max(2, matrix.max())), aspect='auto')
    for i in range(2):
        for j in range(2):
            ax.text(j, i, f'{matrix[i, j]:,} branches\n{length[i, j]:.2f} mm', ha='center', va='center',
                    color='white' if matrix[i, j] >= matrix.max() / 3 else 'black')
    ax.set_xticks([0, 1], ['Threshold capillary-sized', 'Threshold noncapillary-sized'])
    ax.set_yticks([0, 1], ['KMeans smaller', 'KMeans larger'])
    ax.set_title(f"Agreement: {100 * summary['branch_agreement_fraction']:.2f}% of branches; "
                 f"{100 * summary['length_agreement_fraction']:.2f}% of length")
    # Draw every branch, retaining at most 50 points for display only. Measurements
    # and tables above always use the original, full-resolution branch records.
    paths = []
    for branch in branches:
        nodes = np.asarray(branch['nodes'])
        selected = np.unique(np.linspace(0, len(nodes) - 1, min(50, len(nodes))).astype(int))
        paths.append(vertices[nodes[selected]][:, [2, 1]] / 1000)
    colors = np.array(['#b8c3cb', '#df732d'])
    bounds = vertices[:, [2, 1]] / 1000
    for j, (labels, title) in enumerate([(original, 'Original KMeans classes'), (threshold, 'Fixed radius threshold'),
                                         (np.where(original != threshold, 2, 1), 'Disagreement branches highlighted')]):
        ax = fig.add_subplot(grid[1, 2 * j:2 * j + 2])
        palette = colors if j < 2 else np.array(['#d9dde0', '#b5268c'])
        for label in [1, 2]:
            selected = [path for path, value in zip(paths, labels) if value == label]
            ax.add_collection(LineCollection(selected, colors=palette[label - 1],
                              linewidths=0.15 if label == 1 else 0.65, alpha=0.5 if label == 1 else 0.9,
                              rasterized=True))
        ax.set_xlim(bounds[:, 0].min(), bounds[:, 0].max())
        ax.set_ylim(bounds[:, 1].max(), bounds[:, 1].min())
        ax.set_aspect('equal')
        ax.set(xlabel='Local x (µm)', ylabel='Local y (µm)', title=title)
    fig.suptitle(f"MICrONS: original two-class caliber split versus a {summary['radius_threshold_um']:g} µm radius rule\n"
                 'Branch-level comparison; no anatomical labels used, no skeleton or dense volume recomputed', fontsize=12)
    fig.savefig(destination / 'comparison.png', dpi=200)
    fig.savefig(destination / 'comparison.pdf')
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--radius-threshold-um', type=float, default=3.5)
    args = parser.parse_args()
    run, destination = args.run.resolve(), args.output.resolve()
    if destination.exists() and any(destination.iterdir()):
        parser.error('Output directory must be new or empty; preserve earlier analyses')
    branches = json.loads((run / 'branches.json').read_text())
    metrics = json.loads((run / 'metrics.json').read_text())
    summary, ids, radius, length, original, threshold = compare(branches, metrics, args.radius_threshold_um)
    with np.load(run / 'graph.npz', allow_pickle=False) as graph:
        vertices = graph['vertices']
    summary['created_utc'] = datetime.now(timezone.utc).isoformat()
    summary['run_directory'] = str(run)
    summary['source_sha256'] = {name: fingerprint(run / name) for name in
        ['branches.json', 'metrics.json', 'graph.npz', 'resolved-config.yaml', 'provenance.json'] if (run / name).is_file()}
    summary['analysis_script_sha256'] = fingerprint(Path(__file__))
    stage_path = run / 'graph.stage.json'
    if stage_path.is_file():
        stage = json.loads(stage_path.read_text())
        for name, digest in stage['artifacts'].items():
            if name in summary['source_sha256'] and summary['source_sha256'][name] != digest:
                raise ValueError(f'Saved artifact hash mismatch: {name}')
        summary['graph_fingerprint'] = stage['fingerprint']
    destination.mkdir(parents=True, exist_ok=True)
    write_tables(destination, branches, ids, radius, length, original, threshold, vertices)
    plot(destination, summary, branches, radius, original, threshold, vertices)
    (destination / 'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
