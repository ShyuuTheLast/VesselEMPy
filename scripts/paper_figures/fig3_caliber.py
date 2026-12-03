"""Fig 3: caliber classes on the full mouse volume (A, B) and a mixed-caliber junction
projected with point seeds and raw branch classes versus the packaged result (D).
Fig 3C is in plots.py.

Usage: python fig3_caliber.py [overview|junction|all]
Needs ~64 GB for the overview (labels downsampled 4x in y and x for meshing).
"""
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pyvista as pv
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).parent))
from common import GREY, OUT, RUNS, View, load_run, mask_mesh, plotter, save, to_xyz

SMALL, LARGE = '#2a78d6', '#eb6834'
CLASS_COLORS = {1: SMALL, 2: LARGE}
run, graph, branches = load_run('mouse_full_caliber')
out = OUT / 'fig3'
DOWN = (1, 4, 4)  # ZYX stride for whole-volume meshes: 1280 x 1024 x 1024 nm
OVERVIEW_DIR = (-1, -0.45, -0.6)  # camera looks along this XYZ direction


def overview():
    with h5py.File(run / 'segmentation.h5', 'r') as f:
        d = f['main']
        spacing = np.asarray(d.attrs['voxel_size_nm'], float)
        labels = np.concatenate([d[z:z + 32, ::DOWN[1], ::DOWN[2]] for z in range(0, d.shape[0], 32)])
    step_spacing = spacing * DOWN
    meshes = {k: mask_mesh(labels == k, step_spacing, smooth=10) for k in (1, 2)}
    for k, m in meshes.items():
        m.save(out / f'mesh_class{k}.vtp')
    # Oblique view with z (the 1280 nm axis, cortical depth) up; orthographic for a true scale bar.
    view = View(np.vstack([m.points[::50] for m in meshes.values()]), OVERVIEW_DIR, (0, 0, 1), width_px=2400)
    for name, show in (('fig3a_both', {1: 1.0, 2: 1.0}), ('fig3b_large', {2: 1.0}),
                       ('fig3b_small', {1: 1.0}), ('fig3b_large_in_context', {1: 0.08, 2: 1.0})):
        p = plotter(view.window)
        for k, opacity in show.items():
            p.add_mesh(meshes[k], color=CLASS_COLORS[k] if opacity == 1 else GREY, opacity=opacity,
                       smooth_shading=True, specular=0.2)
        view.scale_bar(p, 200_000)
        save(p, out / f'{name}.png', view)


def junction_candidates():
    """Junctions where a larger-class trunk passes through and a smaller branch leaves."""
    deg = np.bincount(graph['edges'].ravel(), minlength=len(graph['vertices']))
    incident = {}
    for b in branches:
        for n in (b['nodes'][0], b['nodes'][-1]):
            if deg[n] > 2:
                incident.setdefault(n, []).append(b)
    found = []
    for n, bs in incident.items():
        classes = [b['caliber_class'] for b in bs]
        if classes.count(2) >= 2 and classes.count(1) >= 1:
            found.append((n, graph['radius'][n]))
    return sorted(found, key=lambda t: -t[1])


def project(crop_labels, spacing, origin_vox, use_final):
    """Nearest-seed projection inside a crop. use_final=False: point seeds carrying each
    node's raw branch class (no ellipsoids, sandwich or end relabelling)."""
    shape = np.array(crop_labels.shape)
    vox = graph['vertices'] / spacing - origin_vox
    near = np.flatnonzero(((vox > -40) & (vox < shape + 40)).all(1))
    if use_final:
        return None  # read from the packaged segmentation instead
    owner_class = np.zeros(len(graph['vertices']), np.uint32)
    for b in branches:
        owner_class[b['nodes']] = b['caliber_class']
    # Junction nodes take the larger incident class only in the packaged run; here they carry
    # whichever branch wrote last, matching a plain per-branch projection.
    seeds = near[owner_class[near] > 0]
    tree = cKDTree(vox[seeds] * spacing)
    fg = np.argwhere(crop_labels > 0)
    _, idx = tree.query(fg * spacing, workers=-1)
    result = np.zeros_like(crop_labels)
    result[tuple(fg.T)] = owner_class[seeds][idx]
    return result


def junction(count=80, radius_um=(4, 9), half_um=(4, 30, 30)):
    """2D xy slice through a mid-sized mixed junction: point seeds with raw branch classes
    versus the packaged projection. A slice at 256 nm pixels avoids the 1280 nm z terracing."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    with h5py.File(run / 'segmentation.h5', 'r') as f:
        d = f['main']
        spacing = np.asarray(d.attrs['voxel_size_nm'], float)
        half = np.ceil(np.array(half_um) * 1e3 / spacing).astype(int)
        scored = []
        for n, r in junction_candidates():
            if not radius_um[0] * 1e3 <= r <= radius_um[1] * 1e3:
                continue
            c = (graph['vertices'][n] / spacing).astype(int)
            lo, hi = np.maximum(c - half, 0), np.minimum(c + half + 1, d.shape)
            final = d[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]
            naive = project(final, spacing, lo, False)
            z = c[0] - lo[0]
            # Trunk-wall pixels the side branch claims without the junction handling, in this slice.
            scored.append((int(((naive[z] == 1) & (final[z] == 2)).sum()), int(n), lo, z, final[z], naive[z]))
            if len(scored) >= count:
                break
    scored.sort(key=lambda t: -t[0])
    diff, n, lo, z, final, naive = scored[0]
    slab = np.abs(graph['vertices'][:, 0] - (lo[0] + z) * spacing[0]) <= spacing[0] / 2
    inside = slab & (np.abs(graph['vertices'][:, 1:] - graph['vertices'][n][1:]) < half[1:] * spacing[1:]).all(1)
    pts = (graph['vertices'][inside, 1:] - lo[1:] * spacing[1:]) / 1e3
    cmap = ListedColormap(['white', SMALL, LARGE])
    extent = (0, final.shape[1] * spacing[2] / 1e3, final.shape[0] * spacing[1] / 1e3, 0)
    fig, axes = plt.subplots(1, 2, figsize=(4.0, 2.4), dpi=300, sharey=True)
    for ax, img, title in zip(axes, (naive, final), ('Point seeds, branch classes', 'VesselEMPy projection')):
        ax.imshow(img, cmap=cmap, vmin=0, vmax=2, extent=extent, interpolation='nearest')
        ax.scatter(pts[:, 1], pts[:, 0], s=1.5, c='black', linewidths=0)
        j = (graph['vertices'][n, 1:] - lo[1:] * spacing[1:]) / 1e3
        ax.scatter([j[1]], [j[0]], s=22, facecolors='white', edgecolors='black', linewidths=0.7)
        ax.set_title(title, fontsize=7)
        ax.set_xlabel('x (µm)', fontsize=7)
        ax.tick_params(labelsize=6.5)
        for sp in ax.spines.values():
            sp.set_color('#c3c2b7')
    axes[0].set_ylabel('y (µm)', fontsize=7)
    fig.tight_layout()
    fig.savefig(out / 'fig3d_junction_slice.png'), fig.savefig(out / 'fig3d_junction_slice.pdf')
    plt.close(fig)
    info = dict(junction_node=n, junction_zyx_nm=graph['vertices'][n].tolist(),
                junction_radius_um=round(float(graph['radius'][n]) / 1e3, 2),
                slice_z_vox=int(lo[0] + z), crop_origin_zyx_vox=lo.tolist(),
                trunk_pixels_claimed_by_side_branch_naive=diff,
                slice_pixels=dict(naive_small=int((naive == 1).sum()), naive_large=int((naive == 2).sum()),
                                  final_small=int((final == 1).sum()), final_large=int((final == 2).sum())),
                candidates_scored=[(s[1], s[0]) for s in scored[:10]])
    (out / 'fig3d_junction.json').write_text(json.dumps(info, indent=1))
    print(json.dumps(info, indent=1))


if __name__ == '__main__':
    out.mkdir(parents=True, exist_ok=True)
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if what in ('junction', 'all'):
        junction()
    if what in ('overview', 'all'):
        overview()
