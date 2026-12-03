"""Assemble the rendered panels into finished multi-panel figures (7.5 in wide, 300 dpi).

Each figure is a list of rows; each row is a list of panels laid out justified to the full
width, so every row's height follows from its images' aspect ratios. A panel letter is drawn
on the first image of each lettered group.

Usage: python assemble.py [1 2 3 4]
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
from PIL import Image

sys.path.insert(0, str(Path(__file__).parent))
from common import OUT
from plots import HOP_BINS, HOP_COLORS, LARGE, SMALL

WIDTH_IN, DPI, GAP_IN, MARGIN_IN = 7.5, 300, 0.08, 0.05
INK, MUTED = '#0b0b0b', '#52514e'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7})


def trim(path, pad=12):
    """Load an image and crop surrounding white space."""
    im = np.asarray(Image.open(path).convert('RGB'))
    ink = (im < 245).any(-1)
    ys, xs = np.flatnonzero(ink.any(1)), np.flatnonzero(ink.any(0))
    y0, y1 = max(ys[0] - pad, 0), min(ys[-1] + pad + 1, im.shape[0])
    x0, x1 = max(xs[0] - pad, 0), min(xs[-1] + pad + 1, im.shape[1])
    return im[y0:y1, x0:x1]


class Panel:
    def __init__(self, path, letter=None, title=None, weight=1.0):
        self.image = trim(path)
        self.letter, self.title = letter, title
        self.aspect = self.image.shape[1] / self.image.shape[0] * weight  # weight widens a panel


def compose(rows, path, legends=(), title_h=0.14):
    """rows: list of lists of Panel. legends: list of (row_index, callable(fig, rect_in))."""
    usable = WIDTH_IN - 2 * MARGIN_IN
    heights = []
    for row in rows:
        gaps = GAP_IN * (len(row) - 1)
        h = (usable - gaps) / sum(p.aspect for p in row)
        heights.append(h + (title_h if any(p.title for p in row) else 0))
    legend_h = 0.22 * len(legends)
    total = sum(heights) + GAP_IN * (len(rows) - 1) + 2 * MARGIN_IN + legend_h
    fig = plt.figure(figsize=(WIDTH_IN, total), dpi=DPI)
    y = total - MARGIN_IN
    for row, h in zip(rows, heights):
        has_title = any(p.title for p in row)
        img_h = h - (title_h if has_title else 0)
        x = MARGIN_IN
        for p in row:
            w = img_h * p.aspect
            ax = fig.add_axes([x / WIDTH_IN, (y - h) / total, w / WIDTH_IN, img_h / total])
            ax.imshow(p.image, interpolation='lanczos')
            ax.set_xlim(0, p.image.shape[1])
            ax.set_ylim(p.image.shape[0], 0)
            ax.set_aspect('auto')
            ax.axis('off')
            if p.title:
                fig.text((x + w / 2) / WIDTH_IN, (y - title_h * 0.45) / total, p.title,
                         ha='center', va='center', fontsize=6.5, color=MUTED)
            if p.letter:
                fig.text((x + 0.01) / WIDTH_IN, (y - 0.01) / total, p.letter, ha='left', va='top',
                         fontsize=10, fontweight='bold', color=INK)
            x += w + GAP_IN
        y -= h + GAP_IN
    for k, draw in enumerate(legends):
        draw(fig, (MARGIN_IN / WIDTH_IN, (MARGIN_IN + 0.22 * (len(legends) - 1 - k)) / total,
                   usable / WIDTH_IN, 0.2 / total))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path.with_suffix('.png'), dpi=DPI)
    fig.savefig(path.with_suffix('.pdf'), dpi=DPI)
    fig.savefig(path.with_suffix('.tif'), dpi=DPI, pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)
    print(path.with_suffix('.png'), f'{WIDTH_IN} x {total:.2f} in')


def legend(items, label=None):
    """items: list of (colour, text). Returns a drawer for compose()."""
    def draw(fig, rect):
        ax = fig.add_axes(rect)
        ax.axis('off')
        handles = [Patch(facecolor=c, edgecolor='none', label=t) for c, t in items]
        ax.legend(handles=handles, loc='center', ncol=len(items), frameon=False, fontsize=6.5,
                  handlelength=1.2, columnspacing=1.2)
        if label:
            ax.text(0.0, 0.5, label, transform=ax.transAxes, ha='left', va='center', fontsize=6.5,
                    color=MUTED)
    return draw


def radius_bar(vmax_um, label='Local radius (µm)'):
    cmap = LinearSegmentedColormap.from_list('r', ['#86b6ef', '#2a78d6', '#184f95', '#0d366b'])

    def draw(fig, rect):
        x, y, w, h = rect
        ax = fig.add_axes([x + w * 0.35, y + h * 0.35, w * 0.3, h * 0.3])
        ax.imshow(np.linspace(0, 1, 256)[None], cmap=cmap, aspect='auto', extent=(0, vmax_um, 0, 1))
        ax.set_yticks([])
        ax.tick_params(labelsize=6, length=2, pad=1)
        for s in ax.spines.values():
            s.set_visible(False)
        fig.text(x + w * 0.34, y + h * 0.5, label, ha='right', va='center', fontsize=6.5, color=MUTED)
    return draw


CALIBER = legend([(SMALL, 'Smaller caliber'), (LARGE, 'Larger caliber')])
HOPS = [(LARGE, 'Trunks (0)')] + [(c, f'{name} hop' + ('' if name == '1' else 's'))
                                  for (_, _, name), c in zip(HOP_BINS, HOP_COLORS)]


def fig1():
    d = OUT / 'fig1'
    kinds = [('branch', 'Branch identity'), ('label', 'Caliber class'),
             ('dist_from_largest', 'Hops from trunk'), ('radius', 'Local radius')]
    rows = [
        [Panel(d / 'fig1a_mask_skeleton.png', 'A', 'Mask and attributed skeleton', weight=1.0),
         Panel(d / 'fig1c_transfer_slice.png', 'C', None)],
        [Panel(d / f'fig1b_skeleton_{k}.png', 'B' if i == 0 else None, t) for i, (k, t) in enumerate(kinds)],
        [Panel(d / f'fig1d_volume_{k}.png', 'D' if i == 0 else None, t) for i, (k, t) in enumerate(kinds)]
        + [Panel(d / 'fig1d_selection.png', None, 'Selection: ≤ 1 hop')],
    ]
    compose(rows, OUT / 'assembled' / 'Fig1', legends=[
        legend([(SMALL, 'Smaller caliber'), (LARGE, 'Larger caliber / trunk')] + HOPS[1:]
               + [('#1baf7a', 'Selected region')]),
        radius_bar(6.0),
    ])


def fig2():
    d = OUT / 'fig2'
    rec = json.loads((d / 'fig2_records.json').read_text())
    sel = next(b for b in rec['all_branches'] if b['id'] == rec['selected'])
    ids = ', '.join(str(i) for i in rec['group'])
    rows = [
        [Panel(d / 'fig2a_skeleton_ids.png', 'A', 'Skeleton with branch identifiers'),
         Panel(d / 'fig2b_branch_instances.png', 'B', 'Branch instances in the mask')],
        [Panel(d / 'fig2c_selected_branch.png', 'C',
               f"Branch {sel['id']}: {sel['length_um']} µm, median radius {sel['median_radius_um']} µm"),
         Panel(d / 'fig2d_multi_branch.png', 'D',
               f"Branches {ids}: {rec['group_length_um']} µm, {rec['group_volume_um3']:,.0f} µm³")],
    ]
    compose(rows, OUT / 'assembled' / 'Fig2')


def fig3():
    d = OUT / 'fig3'
    rows = [
        [Panel(d / 'fig3a_both.png', 'A', 'Caliber classes'),
         Panel(d / 'fig3b_large_in_context.png', 'B', 'Larger caliber, in context')],
        [Panel(d / 'fig3c_radius_histogram.png', 'C', None),
         Panel(d / 'fig3d_junction_slice.png', 'D', None)],
    ]
    compose(rows, OUT / 'assembled' / 'Fig3')


def fig4():
    d = OUT / 'fig4'
    rows = [
        [Panel(d / 'fig4a_skeleton_hops.png', 'A', 'Hops on the skeleton'),
         Panel(d / 'fig4b_volume_hops.png', 'B', 'Hops in the vessel volume')],
        [Panel(d / 'fig4_hop_levels.png', 'C', None),
         Panel(d / 'fig4d_roi_selection.png', 'D', 'Hops ≤ 2 recovered by branch ID')],
    ]
    compose(rows, OUT / 'assembled' / 'Fig4', legends=[
        legend(HOPS + [('#eda100', 'Near trunk, graph-distant')])])


if __name__ == '__main__':
    which = sys.argv[1:] or ['1', '2', '3', '4']
    for w in which:
        globals()[f'fig{w}']()
