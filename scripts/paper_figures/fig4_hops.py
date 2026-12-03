"""Fig 4: graph-hop neighbourhoods around the larger-caliber trunks on the full mouse volume.

A  skeleton coloured by hop count (whole volume)
B  hop projection in the vessel volume (whole volume, meshed at 1024 nm in y and x)
C  per-level path length (plots.py)
D  local ROI: the query "hop count <= 2" turned into branch IDs and recovered from the
   branch volume, next to a vessel that is spatially close but far in the graph.

Usage: python fig4_hops.py [overview|roi|all]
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
from plots import HOP_BINS, HOP_COLORS, LARGE, hop_color

DOWN = (1, 4, 4)
FAR = '#eda100'  # highlight: spatially close to a trunk but graph-distant
SMOOTH = dict(smooth=40, sigma_nm=900)
OVERVIEW_DIR = (-1, -0.45, -0.6)  # same camera direction as Fig 3
out = OUT / 'fig4'
hop_run, graph, branches = load_run('mouse_full_hops')
branch_run = RUNS / 'mouse_full_branch'
by_id = {b['id']: b for b in branches}
hop_of = {b['id']: b['hops_from_largest'] - 1 for b in branches}  # 0 = trunk


def bin_colour(h):
    return LARGE if h == 0 else hop_color(h)


def overview():
    # A: centrelines, one polyline per branch, coloured by hop bin.
    pts = to_xyz(graph['vertices'])
    groups = {}
    for b in branches:
        groups.setdefault(bin_colour(hop_of[b['id']]), []).append(b['nodes'])
    with h5py.File(hop_run / 'segmentation.h5', 'r') as f:
        d = f['main']
        spacing = np.asarray(d.attrs['voxel_size_nm'], float) * DOWN
        labels = np.concatenate([d[z:z + 32, ::DOWN[1], ::DOWN[2]] for z in range(0, d.shape[0], 32)])
    meshes = {}
    for (lo, hi, name), col in [((0, 0, 'trunk'), LARGE)] + list(zip(HOP_BINS, HOP_COLORS)):
        m = mask_mesh((labels >= lo + 1) & (labels <= hi + 1), spacing, smooth=10)
        if m is not None:
            meshes[name] = (m, col)
    view = View(np.vstack([m.points[::50] for m, _ in meshes.values()]), OVERVIEW_DIR, (0, 0, 1), width_px=2400)
    p = plotter(view.window)
    # Far network first and thin, so the trunk neighbourhoods draw on top and stand out.
    widths = {LARGE: 5, HOP_COLORS[0]: 4, HOP_COLORS[1]: 3, HOP_COLORS[2]: 2, HOP_COLORS[3]: 1}
    for col in sorted(groups, key=lambda c: widths[c]):
        cells = np.concatenate([np.r_[len(q), q] for q in groups[col]])
        p.add_mesh(pv.PolyData(pts, lines=cells), color=col, line_width=widths[col])
    view.scale_bar(p, 200_000)
    save(p, out / 'fig4a_skeleton_hops.png', view)
    p = plotter(view.window)
    for m, col in meshes.values():
        p.add_mesh(m, color=col, smooth_shading=True, specular=0.2)
    view.scale_bar(p, 200_000)
    save(p, out / 'fig4b_volume_hops.png', view)


def close_far_pair(min_hop=4, gap_um=2.0):
    """A trunk node and a node of a branch >= min_hop hops away whose surfaces nearly touch,
    closest first. Negative gaps (centreline inside the trunk radius) are skeleton artefacts
    whose voxels the trunk owns, so only separate vessels (0 <= gap) are returned."""
    trunk = np.flatnonzero(graph['dist_from_largest'] == 1)
    far = np.flatnonzero(graph['dist_from_largest'] >= min_hop + 1)
    tree = cKDTree(graph['vertices'][trunk])
    dist, idx = tree.query(graph['vertices'][far], distance_upper_bound=40_000)
    ok = np.isfinite(dist)
    gap = dist[ok] - graph['radius'][far[ok]] - graph['radius'][trunk[idx[ok]]]
    best = np.argsort(gap)
    for k in best:
        if 0 <= gap[k] <= gap_um * 1e3:
            f, t = far[ok][k], trunk[idx[ok][k]]
            yield int(t), int(f), float(gap[k])


def roi(half_um=(40, 75, 75), max_hop=2):
    with h5py.File(branch_run / 'segmentation.h5', 'r') as f:
        d = f['main']
        spacing = np.asarray(d.attrs['voxel_size_nm'], float)
        shape = np.array(d.shape)
        half = np.ceil(np.array(half_um) * 1e3 / spacing).astype(int)
        # Among the closest pairs, keep the one whose far branch is most visible inside the ROI.
        best = None
        for k, (t, fnode, gap) in enumerate(close_far_pair()):
            if k >= 40:
                break
            fid = int(graph['branch'][fnode])
            centre = ((graph['vertices'][t] + graph['vertices'][fnode]) / 2 / spacing).astype(int)
            lo_k, hi_k = np.clip(centre - half, 0, shape), np.clip(centre + half, 0, shape)
            crop_k = d[lo_k[0]:hi_k[0], lo_k[1]:hi_k[1], lo_k[2]:hi_k[2]]
            seen = int((crop_k == fid).sum())
            if best is None or seen > best[0]:
                best = (seen, t, fnode, gap, fid, lo_k, crop_k)
        _, t, fnode, gap, far_id, lo, crop = best
    origin = lo * spacing
    ids = np.unique(crop[crop > 0])
    selected = [int(i) for i in ids if hop_of[int(i)] <= max_hop]
    view = View(to_xyz(origin) + np.array([[0, 0, 0], to_xyz(np.array(crop.shape) * spacing)]),
                (0, 0, 1), (0, -1, 0), margin=0.0, bottom=0.1, width_px=2000)
    p = plotter(view.window)
    rest = np.isin(crop, selected + [far_id], invert=True) & (crop > 0)
    m = mask_mesh(rest, spacing, origin, **SMOOTH)
    if m is not None:
        p.add_mesh(m, color=GREY, opacity=0.15, smooth_shading=True)
    for h in range(max_hop + 1):
        m = mask_mesh(np.isin(crop, [i for i in selected if hop_of[i] == h]), spacing, origin, **SMOOTH)
        if m is not None:
            p.add_mesh(m, color=bin_colour(h), smooth_shading=True)
    m = mask_mesh(crop == far_id, spacing, origin, **SMOOTH)
    p.add_mesh(m, color=FAR, smooth_shading=True)
    p.add_point_labels([to_xyz(graph['vertices'][fnode])], [f'{hop_of[far_id]} hops'], font_size=72,
                       shape_color='white', shape_opacity=0.85, text_color='black', always_visible=True,
                       show_points=False)
    view.scale_bar(p, 20_000)
    save(p, out / 'fig4d_roi_selection.png', view)

    # Whole-volume query numbers; voxel counts come from the branch projection's metadata.
    counts = json.loads((branch_run / 'segmentation.json').read_text())['voxel_counts']
    voxel_um3 = np.prod(spacing) / 1e9
    query = [b for b in branches if 1 <= hop_of[b['id']] <= max_hop]
    within = [b for b in branches if hop_of[b['id']] <= max_hop]
    info = dict(
        roi_origin_zyx_vox=lo.tolist(), roi_shape=list(crop.shape), trunk_node=t, far_node=fnode,
        far_branch=far_id, far_hops=hop_of[far_id], surface_gap_um=round(gap / 1e3, 2),
        roi_selected_branches=len(selected),
        query=f'hop count 1..{max_hop} (smaller-caliber, excluding trunks)',
        query_branches=len(query),
        query_length_um=round(sum(b['length_nm'] for b in query) / 1e3, 1),
        query_volume_um3=round(sum(counts.get(str(b['id']), 0) for b in query) * voxel_um3, 1),
        with_trunks_branches=len(within),
        with_trunks_length_um=round(sum(b['length_nm'] for b in within) / 1e3, 1),
        with_trunks_volume_um3=round(sum(counts.get(str(b['id']), 0) for b in within) * voxel_um3, 1))
    (out / 'fig4d_roi.json').write_text(json.dumps(info, indent=1))
    print(json.dumps(info, indent=1))


if __name__ == '__main__':
    out.mkdir(parents=True, exist_ok=True)
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if what in ('roi', 'all'):
        roi()
    if what in ('overview', 'all'):
        overview()
