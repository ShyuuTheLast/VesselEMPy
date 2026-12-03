"""Fig 1 panels from the synthetic network (fig1_synthetic.py, then VesselEMPy run per attribute).

A  mask with the attributed skeleton (node spheres sized by local radius)
B  the same skeleton coloured by branch, caliber class, hop count and radius
C  attribute transfer in one slice: foreground pixels take the value of the nearest seed
D  the four projected volumes and one selected region
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from matplotlib.colors import LinearSegmentedColormap, ListedColormap

sys.path.insert(0, str(Path(__file__).parent))
from common import GREY, OUT, RUNS, View, color, label_meshes, mask_mesh, plotter, save, segmentation, to_xyz
from plots import LARGE, SMALL, hop_color

root = RUNS / 'synthetic'
out = OUT / 'fig1'
graph = dict(np.load(root / 'branch' / 'graph.npz', allow_pickle=True))
branches = json.loads((root / 'branch' / 'branches.json').read_text())
SELECTED = '#1baf7a'  # highlight for a user selection, distinct from the class colours
radius_cmap = LinearSegmentedColormap.from_list('r', ['#86b6ef', '#2a78d6', '#184f95', '#0d366b'])
pts = to_xyz(graph['vertices'])
hops = {b['id']: b['hops_from_largest'] - 1 for b in branches}


def node_values(kind):
    """Per-branch colour for categorical attributes, scalar radius otherwise."""
    if kind == 'branch':
        return {b['id']: color(b['id']) for b in branches}
    if kind == 'label':
        return {b['id']: SMALL if b['caliber_class'] == 1 else LARGE for b in branches}
    if kind == 'dist_from_largest':
        return {b['id']: LARGE if hops[b['id']] == 0 else hop_color(hops[b['id']]) for b in branches}


def skeleton_tubes(p, kind, radius_nm=500):
    if kind == 'radius':
        lines = np.concatenate([np.r_[len(b['nodes']), b['nodes']] for b in branches])
        poly = pv.PolyData(pts, lines=lines)
        poly['radius_um'] = graph['radius'] / 1e3
        p.add_mesh(poly.tube(radius=radius_nm), scalars='radius_um', cmap=radius_cmap, show_scalar_bar=False)
        return
    colours = node_values(kind)
    for b in branches:
        p.add_mesh(pv.PolyData(pts[b['nodes']], lines=np.r_[len(b['nodes']), np.arange(len(b['nodes']))]).tube(radius=radius_nm),
                   color=colours[b['id']], smooth_shading=True)


mask, spacing = segmentation(root / 'branch')
mask_surface = mask_mesh(mask > 0, spacing, smooth=20)
view = View(mask_surface.points, (0.35, 0.25, 1), (0, -1, 0), margin=0.04, bottom=0.08, width_px=2400)


def panel_a():
    p = plotter(view.window)
    p.add_mesh(mask_surface, color=GREY, opacity=0.25, smooth_shading=True)
    skeleton_tubes(p, 'radius', 250)
    every = np.arange(0, len(pts), 18)
    spheres = pv.PolyData(pts[every])
    spheres['r'] = graph['radius'][every]
    p.add_mesh(spheres.glyph(geom=pv.Sphere(radius=1, theta_resolution=16, phi_resolution=16), scale='r', orient=False),
               color='#52514e', opacity=0.35, smooth_shading=True)
    deg = np.bincount(graph['edges'].ravel(), minlength=len(pts))
    p.add_mesh(pv.PolyData(pts[deg > 2]).glyph(geom=pv.Sphere(radius=900), scale=False, orient=False), color='white')
    view.scale_bar(p, 20_000)
    save(p, out / 'fig1a_mask_skeleton.png', view)


def panel_b():
    for kind in ('branch', 'label', 'dist_from_largest', 'radius'):
        p = plotter(view.window)
        p.add_mesh(mask_surface, color=GREY, opacity=0.12, smooth_shading=True)
        skeleton_tubes(p, kind, 700)
        save(p, out / f'fig1b_skeleton_{kind}.png', view)


def panel_c(z_um=22.0):
    """One z slice: pixels coloured by the projected branch, seeds as black dots."""
    z = int(round(z_um * 1e3 / spacing[0]))
    labels = segmentation(root / 'branch')[0][z]
    near = np.abs(graph['vertices'][:, 0] - z * spacing[0]) <= spacing[0] * 1.5
    ids = sorted(b['id'] for b in branches)
    lut = np.ones((max(ids) + 1, 4))
    for i in ids:
        lut[i, :3] = color(i)
    rgb = lut[labels]
    rgb[labels == 0] = (1, 1, 1, 1)
    fig, ax = plt.subplots(figsize=(3.3, 3.4), dpi=300)
    extent = (0, labels.shape[1] * spacing[2] / 1e3, labels.shape[0] * spacing[1] / 1e3, 0)
    ax.imshow(rgb, extent=extent, interpolation='nearest')
    v = graph['vertices'][near] / 1e3
    owned = graph['branch'][near] > 0
    ax.scatter(v[owned, 2], v[owned, 1], s=2, c='black', linewidths=0)
    ax.scatter(v[~owned, 2], v[~owned, 1], s=14, facecolors='white', edgecolors='black', linewidths=0.6)
    ax.set_xlabel('x (µm)', fontsize=7)
    ax.set_ylabel('y (µm)', fontsize=7)
    ax.tick_params(labelsize=6.5)
    ax.set_title(f'Nearest-seed assignment, z = {z_um:g} µm', fontsize=7)
    for s in ax.spines.values():
        s.set_color('#c3c2b7')
    fig.tight_layout()
    fig.savefig(out / 'fig1c_transfer_slice.png'), fig.savefig(out / 'fig1c_transfer_slice.pdf')
    plt.close(fig)


def panel_d():
    for kind in ('branch', 'label', 'dist_from_largest', 'radius'):
        labels, sp = segmentation(root / kind)
        p = plotter(view.window)
        if kind == 'radius':
            m = mask_surface.copy()
            # Colour each surface vertex by the projected radius of its nearest foreground voxel.
            from scipy.ndimage import distance_transform_edt
            _, nearest = distance_transform_edt(labels == 0, sampling=sp, return_indices=True)
            idx = np.clip((to_xyz(m.points)[:, ::-1] / sp).round().astype(int), 0, np.array(labels.shape) - 1)
            m['radius_um'] = labels[tuple(nearest[:, idx[:, 0], idx[:, 1], idx[:, 2]])] / 1e3
            p.add_mesh(m, scalars='radius_um', cmap=radius_cmap, show_scalar_bar=False, smooth_shading=True)
        else:
            if kind == 'branch':
                colours = {i: color(i) for i in np.unique(labels[labels > 0])}
            elif kind == 'label':
                colours = {1: SMALL, 2: LARGE}
            else:
                colours = {i: LARGE if i == 1 else hop_color(int(i) - 1) for i in np.unique(labels[labels > 0])}
            for i, m in label_meshes(labels.astype(np.int64), sp).items():
                p.add_mesh(m, color=colours[i], smooth_shading=True)
        save(p, out / f'fig1d_volume_{kind}.png', view)
    # Selected region: everything within one hop of the trunk, recovered from branch IDs.
    sel = [b['id'] for b in branches if hops[b['id']] <= 1]
    labels, sp = segmentation(root / 'branch')
    p = plotter(view.window)
    p.add_mesh(mask_surface, color=GREY, opacity=0.15, smooth_shading=True)
    p.add_mesh(mask_mesh(np.isin(labels, sel), sp, smooth=20), color=SELECTED, smooth_shading=True)
    save(p, out / 'fig1d_selection.png', view)


if __name__ == '__main__':
    out.mkdir(parents=True, exist_ok=True)
    panel_a(), panel_b(), panel_c(), panel_d()
