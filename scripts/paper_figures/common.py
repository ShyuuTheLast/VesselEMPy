"""Shared loading, meshing and offscreen rendering for the VesselEMPy paper figures.

All geometry is kept in physical nm. Arrays are ZYX; pyvista receives XYZ.
"""
from VesselEMPy.research_paths import research_path
import colorsys
import json
import os
from pathlib import Path

os.environ.pop('DISPLAY', None)  # force EGL offscreen; X forwarding only adds warnings

import h5py
import numpy as np
import pyvista as pv
from scipy import ndimage
from skimage.measure import marching_cubes

pv.OFF_SCREEN = True
ROOT = research_path('shared')
RUNS = ROOT / 'pipeline-thinning'
OUT = ROOT / 'paper_figures'
GREY = '#b8b8b8'


def color(identifier):
    """Same deterministic colour as VesselEMPy.viewer.color."""
    r, g, b = colorsys.hsv_to_rgb((int(identifier) * 0.61803398875) % 1, .72, .95)
    return (r, g, b)


def load_run(name):
    run = RUNS / name
    graph = dict(np.load(run / 'graph.npz', allow_pickle=True))
    branches = json.loads((run / 'branches.json').read_text())
    return run, graph, branches


def segmentation(run, crop=None):
    with h5py.File(Path(run) / 'segmentation.h5', 'r') as f:
        d = f['main']
        spacing = np.asarray(d.attrs['voxel_size_nm'], float)
        array = d[crop] if crop is not None else d[...]
    return array, spacing


def to_xyz(points_zyx):
    return np.asarray(points_zyx)[..., ::-1]


def mask_mesh(mask, spacing, origin_zyx=(0, 0, 0), smooth=20, step=1, sigma_nm=None):
    """Surface of a binary ZYX mask in nm, as an XYZ pyvista mesh (None when empty).
    sigma_nm smooths in physical units, which hides z terracing on anisotropic data."""
    if not mask.any():
        return None
    padded = np.pad(mask.astype(np.float32), 1)
    sigma = 0.6 if sigma_nm is None else np.maximum(sigma_nm / np.asarray(spacing, float), 0.5)
    padded = ndimage.gaussian_filter(padded, sigma)
    verts, faces, _, _ = marching_cubes(padded, 0.5, spacing=tuple(spacing), step_size=step)
    verts = verts - spacing + np.asarray(origin_zyx, float)
    mesh = pv.PolyData(to_xyz(verts), np.hstack([np.full((len(faces), 1), 3), faces]).ravel())
    return mesh.smooth_taubin(n_iter=smooth, pass_band=0.1) if smooth else mesh


def label_meshes(labels, spacing, ids=None, origin_zyx=(0, 0, 0), **kw):
    """One mesh per label, meshing each label inside its own bounding box."""
    ids = np.unique(labels[labels > 0]) if ids is None else ids
    objects = ndimage.find_objects(labels.astype(np.int64) if labels.dtype != np.int64 else labels)
    out = {}
    for i in ids:
        if i - 1 >= len(objects) or objects[i - 1] is None:
            continue
        box = objects[i - 1]
        offset = np.asarray(origin_zyx, float) + np.array([s.start for s in box]) * spacing
        mesh = mask_mesh(labels[box] == i, spacing, offset, **kw)
        if mesh is not None:
            out[int(i)] = mesh
    return out


def polylines(graph, paths):
    """Centreline polylines (XYZ nm) for a list of node paths."""
    pts, cells, n = [], [], 0
    for p in paths:
        pts.append(to_xyz(graph['vertices'][p]))
        cells.append(np.r_[len(p), np.arange(n, n + len(p))])
        n += len(p)
    return pv.PolyData(np.vstack(pts), lines=np.concatenate(cells))


def plotter(size=(2000, 1600)):
    p = pv.Plotter(off_screen=True, window_size=size)
    p.set_background('white')
    p.enable_anti_aliasing('ssaa')
    p.enable_parallel_projection()  # orthographic, so scale bars are true lengths
    return p


class View:
    """Orthographic view along `direction` with `up`, fitted to a point cloud (XYZ nm).
    Reuse one View across panels so they share the camera and scale bar exactly."""

    def __init__(self, points_xyz, direction, up, margin=0.06, aspect=None, bottom=0.08, pad=0.0, width_px=2400):
        self.d = np.asarray(direction, float) / np.linalg.norm(direction)
        u = np.asarray(up, float)
        self.up = u - u.dot(self.d) * self.d
        self.up /= np.linalg.norm(self.up)
        self.right = np.cross(self.d, self.up)
        pts = np.asarray(points_xyz, float)
        x, y = pts @ self.right, pts @ self.up
        lo, hi = np.array([x.min(), y.min()]), np.array([x.max(), y.max()])
        grow = pad * (hi - lo).max()  # absolute context around the data, e.g. for a zoomed panel
        lo, hi = lo - grow, hi + grow
        size = (hi - lo) * (1 + 2 * margin)
        if aspect is None:  # window follows the data, within readable limits
            aspect = float(np.clip(size[0] / (size[1] / (1 - bottom)), 0.8, 2.4))
        self.window = (width_px, int(round(width_px / aspect)))
        # Leave a band of `bottom` (fraction of the height) for the scale bar, then match aspect.
        size[1] = max(size[1] / (1 - bottom), size[0] / aspect)
        size[0] = size[1] * aspect
        mid = (lo + hi) / 2
        mid[1] -= bottom * size[1] / 2  # centre the data in the area above the band
        depth = pts @ self.d
        self.centre = self.right * mid[0] + self.up * mid[1] + self.d * depth.mean()
        self.half_h = size[1] / 2
        self.width = size[0]
        self.data_lo = lo

    def apply(self, p):
        p.camera.focal_point = self.centre
        p.camera.position = self.centre - self.d * 1e7
        p.camera.up = self.up
        p.camera.parallel_scale = self.half_h
        p.reset_camera_clipping_range()

    def scale_bar(self, p, length_nm, label=None, color='black', width=14):
        """Horizontal bar in the lower-left corner; a true length in this orthographic view."""
        left = self.centre - self.right * (self.width / 2) * 0.92 - self.up * self.half_h * 0.92
        end = left + self.right * length_nm
        p.add_lines(np.array([left, end]), color=color, width=width)
        label = label or f'{length_nm / 1000:g} µm'
        p.add_point_labels([(left + end) / 2 + self.up * self.half_h * 0.07], [label], font_size=64, shape=None,
                           show_points=False, text_color=color, always_visible=True,
                           justification_horizontal='center')


def principal_view(points_xyz, up_hint=(0, 0, 1), tilt_deg=0, **kw):
    """Look along the thinnest principal axis, which separates overlapping branches best,
    optionally tilted about the screen horizontal by tilt_deg."""
    pts = np.asarray(points_xyz, float)
    _, _, axes = np.linalg.svd(pts - pts.mean(0), full_matrices=False)
    direction, up = axes[2], axes[1]
    if np.dot(up, up_hint) < 0:
        up = -up
    t = np.radians(tilt_deg)
    direction, up = np.cos(t) * direction + np.sin(t) * up, np.cos(t) * up - np.sin(t) * direction
    return View(pts, direction, up, **kw)


def save(p, path, view=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if view is not None:
        view.apply(p)
    p.screenshot(str(path))
    p.close()
    return path
