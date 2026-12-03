"""Fig 2: macaque branch instances, one selected branch with its centreline, and a
multi-branch selection with linked measurements.

Usage: python fig2_macaque.py [run] [selected_branch_id]
"""
import json
import os
import sys
from itertools import combinations
from pathlib import Path

import networkx as nx
import numpy as np
import pyvista as pv

sys.path.insert(0, str(Path(__file__).parent))
from common import GREY, OUT, View, color, label_meshes, load_run, plotter, polylines, principal_view, save, segmentation, to_xyz

run_name = sys.argv[1] if len(sys.argv) > 1 else 'macaque_176nm_p2'
run, graph, branches = load_run(run_name)
labels, spacing = segmentation(run)
out = OUT / 'fig2'
by_id = {b['id']: b for b in branches}

# Junction nodes and branch adjacency (branches sharing a junction).
degree = np.bincount(graph['edges'].ravel(), minlength=len(graph['vertices']))
junction_nodes = np.flatnonzero(degree > 2)
ends = {b['id']: (b['nodes'][0], b['nodes'][-1]) for b in branches}
adjacency = nx.Graph()
adjacency.add_nodes_from(by_id)
for a, b in combinations(by_id, 2):
    shared = set(ends[a]) & set(ends[b])
    if shared & set(junction_nodes.tolist()):
        adjacency.add_edge(a, b)

# C: a branch with junctions at both ends, nearest median length among those (typical, visible).
# D: the best-connected branch and its junction neighbours.
interior = sorted((b for b in branches if all(degree[n] > 2 for n in ends[b['id']])), key=lambda b: b['length_nm'])
selected = int(sys.argv[2]) if len(sys.argv) > 2 else (interior or branches)[len(interior or branches) // 2]['id']
hub = int(sys.argv[3]) if len(sys.argv) > 3 else max(by_id, key=lambda i: (adjacency.degree[i], by_id[i]['length_nm']))
group = sorted({hub, *adjacency[hub]})

meshes = label_meshes(labels, spacing, step=1)
voxel_um3 = np.prod(spacing) / 1e9
voxels = {int(i): int(n) for i, n in zip(*np.unique(labels[labels > 0], return_counts=True))}
all_points = np.vstack([m.points for m in meshes.values()])
view = principal_view(all_points, tilt_deg=float(os.environ.get('FIG2_TILT', 35)))
sel_points = meshes[selected].points
# Panel C zooms on the selected branch, in the same orientation as A and B.
zoom = View(sel_points, view.d, view.up, pad=0.35, aspect=1.25)


def tubes(paths, radius_nm=1200):
    return polylines(graph, paths).tube(radius=radius_nm, n_sides=16)


def junction_spheres(nodes, radius_nm=2500):
    return pv.PolyData(to_xyz(graph['vertices'][nodes])).glyph(geom=pv.Sphere(radius=radius_nm), scale=False)


# A: skeleton coloured by branch, IDs at the path midpoint, mask in grey.
p = plotter(view.window)
for i, m in meshes.items():
    p.add_mesh(m, color=GREY, opacity=0.18, smooth_shading=True)
for b in branches:
    p.add_mesh(tubes([b['nodes']]), color=color(b['id']), smooth_shading=True)
p.add_mesh(junction_spheres(junction_nodes), color='white', smooth_shading=True)
p.add_point_labels(to_xyz(np.array([graph['vertices'][b['nodes'][len(b['nodes']) // 2]] for b in branches])),
                   [str(b['id']) for b in branches], font_size=56, shape_color='white', shape_opacity=0.85,
                   text_color='black', show_points=False, always_visible=True)
view.scale_bar(p, 50_000)
save(p, out / 'fig2a_skeleton_ids.png', view)

# B: branch instances projected into the mask, same camera.
p = plotter(view.window)
for i, m in meshes.items():
    p.add_mesh(m, color=color(i), smooth_shading=True)
view.scale_bar(p, 50_000)
save(p, out / 'fig2b_branch_instances.png', view)

# C: one selected branch with its centreline and end junctions; others faded.
sel = by_id[selected]
p = plotter(zoom.window)
for i, m in meshes.items():
    if i != selected:
        p.add_mesh(m, color=GREY, opacity=0.12, smooth_shading=True)
p.add_mesh(meshes[selected], color=color(selected), opacity=0.45, smooth_shading=True)
p.add_mesh(tubes([sel['nodes']], 700), color='black', smooth_shading=True)
p.add_mesh(junction_spheres([n for n in ends[selected] if degree[n] > 2], 2200), color='white', smooth_shading=True)
zoom.scale_bar(p, 20_000)
save(p, out / 'fig2c_selected_branch.png', zoom)

# D: the selected branch and its junction neighbours as one region.
p = plotter(view.window)
for i, m in meshes.items():
    p.add_mesh(m, color=color(i) if i in group else GREY, opacity=0.6 if i in group else 0.12, smooth_shading=True)
p.add_mesh(tubes([by_id[i]['nodes'] for i in group], 500), color='black', smooth_shading=True)
view.scale_bar(p, 50_000)
save(p, out / 'fig2d_multi_branch.png', view)

table = [dict(id=i, length_um=round(by_id[i]['length_nm'] / 1e3, 1),
              median_radius_um=round(by_id[i]['median_radius_nm'] / 1e3, 2),
              voxels=voxels.get(i, 0), volume_um3=round(voxels.get(i, 0) * voxel_um3, 1)) for i in group]
summary = dict(run=run_name, spacing_zyx_nm=spacing.tolist(), branches=len(branches),
               total_length_um=round(sum(b['length_nm'] for b in branches) / 1e3, 1),
               selected=selected, hub=hub, group=group, group_table=table,
               group_length_um=round(sum(r['length_um'] for r in table), 1),
               group_volume_um3=round(sum(r['volume_um3'] for r in table), 1),
               all_branches=[dict(id=b['id'], length_um=round(b['length_nm'] / 1e3, 1),
                                  median_radius_um=round(b['median_radius_nm'] / 1e3, 2)) for b in branches])
(out / 'fig2_records.json').write_text(json.dumps(summary, indent=1))
print(json.dumps({k: v for k, v in summary.items() if k != 'all_branches'}, indent=1))
