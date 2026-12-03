"""2D chart panels: Fig 3C radius distribution and Fig 4 hop-level counts.

Usage: python plots.py [run_caliber] [run_hops]
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from common import OUT, RUNS

SMALL, LARGE = '#2a78d6', '#eb6834'
INK, MUTED, GRID = '#0b0b0b', '#52514e', '#e1e0d9'
HOP_BINS = [(1, 1, '1'), (2, 2, '2'), (3, 3, '3'), (4, 99, '≥4')]
HOP_COLORS = ['#0d366b', '#2a78d6', '#86b6ef', '#cde2fb']  # near trunks dark; the far network recedes

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.edgecolor': '#c3c2b7',
                     'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED,
                     'axes.spines.top': False, 'axes.spines.right': False})


def hop_color(h):
    """Ordinal blue for hop count h >= 1 (dark = near the trunks)."""
    return next(c for (lo, hi, _), c in zip(HOP_BINS, HOP_COLORS) if lo <= h <= hi)


def records(run):
    return json.loads((RUNS / run / 'branches.json').read_text())


def fig3c(run='mouse_full_caliber'):
    b = records(run)
    r = np.array([x['median_radius_nm'] for x in b]) / 1e3
    cls = np.array([x['caliber_class'] for x in b])
    small, large = r[cls == 1], r[cls == 2]
    centres = small.mean(), large.mean()  # equal to the 1-D KMeans centres
    boundary = sum(centres) / 2  # KMeans decision boundary
    bins = np.arange(0, r.max() + 0.5, 0.5)
    fig, ax = plt.subplots(figsize=(3.3, 2.4), dpi=300)
    ax.hist(small, bins, color=SMALL, label=f'Smaller caliber (n = {len(small):,})', edgecolor='white', linewidth=0.4)
    ax.hist(large, bins, color=LARGE, label=f'Larger caliber (n = {len(large):,})', edgecolor='white', linewidth=0.4)
    ax.set_yscale('log')
    ax.axvline(boundary, color=MUTED, lw=1, ls='--')
    ax.text(boundary + 0.3, ax.get_ylim()[1] * 0.5, f'{boundary:.2f} µm', color=MUTED, fontsize=7, va='top')
    for c, col in zip(centres, (SMALL, LARGE)):
        ax.plot([c], [ax.get_ylim()[1] * 0.9], marker='v', ms=6, color=col, clip_on=False)
    ax.set_xlabel('Branch median radius (µm)')
    ax.set_ylabel('Branches')
    ax.grid(axis='y', color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=6.5, loc='center right', bbox_to_anchor=(1, 0.55))
    fig.tight_layout()
    path = OUT / 'fig3' / 'fig3c_radius_histogram.png'
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path), fig.savefig(path.with_suffix('.pdf'))
    stats = dict(branches=len(b), small=len(small), large=len(large),
                 centres_um=[round(c, 3) for c in centres], boundary_um=round(boundary, 3),
                 smallest_large_median_um=round(large.min(), 3), largest_small_median_um=round(small.max(), 3))
    (path.parent / 'fig3c_stats.json').write_text(json.dumps(stats, indent=1))
    return stats


def fig4_levels(run='mouse_full_hops'):
    b = records(run)
    hops = np.array([x['hops_from_largest'] for x in b])
    length = np.array([x['length_nm'] for x in b]) / 1e3
    # One bar per hop count (stored label - 1); colour by the bin used in the 3D renders.
    rows = []
    for h in range(int(hops.max())):
        m = hops - 1 == h
        rows.append((str(h), m.sum(), length[m].sum(), LARGE if h == 0 else hop_color(h)))
    fig, ax = plt.subplots(figsize=(4.2, 3.4), dpi=300)
    x = np.arange(len(rows))
    ax.bar(x, [r[2] / 1e3 for r in rows], color=[r[3] for r in rows], width=0.78)
    ax.set_xticks(x[::2], [r[0] for r in rows][::2])
    ax.set_xlabel('Branch hops from trunks (0 = trunks)')
    ax.set_ylabel('Summed path length (mm)')
    ax.grid(axis='y', color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    fig.tight_layout()
    path = OUT / 'fig4' / 'fig4_hop_levels.png'
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path), fig.savefig(path.with_suffix('.pdf'))
    table = [dict(level=r[0], branches=int(r[1]), length_um=round(float(r[2]), 1)) for r in rows]
    (path.parent / 'fig4_hop_levels.json').write_text(json.dumps(table, indent=1))
    return table


if __name__ == '__main__':
    print(fig3c(*sys.argv[1:2]))
    if (RUNS / (sys.argv[2] if len(sys.argv) > 2 else 'mouse_full_hops') / 'branches.json').exists():
        print(fig4_levels(*sys.argv[2:3]))
