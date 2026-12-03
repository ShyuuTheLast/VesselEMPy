#!/usr/bin/env python3
"""Experimental, read-only radius comparison on a saved MICrONS graph.

No tracing, topology, projection, or production defaults are changed. Reference
anatomical labels are used only for scoring. Pilot selection and radius
measurements do not use reference labels. Run prepare, measure, then summarize.
"""
from VesselEMPy.research_paths import research_path
from VesselEMPy.analysis_io import table
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import time

import numpy as np

SPACING = np.array([1280., 256., 256.])  # ZYX nm
OFFSET_XYZ = np.array([282112., 245760., 316160.])
BINS = np.array([0, 1.5, 2, 2.5, 3.5, 5.2, 8, np.inf])
ZONES = ["pial_candidate", "ACT", "AV", "CVT", "PA", "PCV",
         "deepCVT", "terminalAV", "terminalPA", "terminalPCV"]
LAYER_DIRS = ["BBs_v7", "skelFinal_ACTs", "skelFinal_AVs_connected",
              "skelFinal_CVTs", "skelFinal_PAs_connected", "skelFinal_PCVs",
              "skelFinal_deepCVTs", "skelFinal_terminalAVs",
              "skelFinal_terminalPAs", "skelFinal_terminalPCVs"]
MAJOR_BITS = sum(1 << i for i in [0, 2, 4, 5])
TRANSITION_BITS = sum(1 << i for i in [1, 3, 6, 7, 8, 9])
NODE_METHODS = ["cached_edt", "local_edt", "mesh_distance", "xs_short_long",
                "xs_ray_mean", "xs_ray_median", "xs_paired_median"]


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()




def read_skeleton(directory):
    info = json.loads((directory / "info").read_text())
    raw = (directory / "3").read_bytes()
    n, e = map(int, np.frombuffer(raw, dtype="<u4", count=2))
    vertices = np.frombuffer(raw, dtype="<f4", count=n * 3, offset=8).reshape(n, 3)
    edges = np.frombuffer(raw, dtype="<u4", count=e * 2, offset=8 + n * 12).reshape(e, 2)
    at, attrs = 8 + n * 12 + e * 8, {}
    for a in info["vertex_attributes"]:
        values = np.frombuffer(raw, dtype=np.dtype(a["data_type"]).newbyteorder("<"),
                               count=n * a["num_components"], offset=at)
        attrs[a["id"]] = values
        at += values.nbytes
    assert at == len(raw)
    assert info.get("transform", [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0]) == [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0]
    return vertices, edges, attrs


def load_graph(run):
    branches = json.loads((run / "branches.json").read_text())
    with np.load(run / "graph.npz") as g:
        vertices, radius = g["vertices"], g["radius"]
    assert len({b["id"] for b in branches}) == len(branches)
    return branches, vertices, radius


def branch_geometry(branch, vertices):
    nodes = np.asarray(branch["nodes"], dtype=int)
    points = vertices[nodes]
    arc = np.r_[0., np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    return nodes, points, arc


def arc_indices(arc, targets):
    right = np.clip(np.searchsorted(arc, targets), 1, len(arc) - 1)
    return np.where(targets - arc[right - 1] <= arc[right] - targets, right - 1, right)


def fit_two(values, weights=None):
    from sklearn.cluster import KMeans
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        model = KMeans(n_clusters=2, random_state=42, n_init=10).fit(
            np.asarray(values).reshape(-1, 1), sample_weight=weights)
    centers = sorted(model.cluster_centers_[:, 0].tolist())
    cutoff = sum(centers) / 2
    return np.asarray(values) > cutoff, centers, cutoff


def prepare(args):
    from scipy.spatial import cKDTree
    start = time.perf_counter()
    args.output.mkdir(parents=True, exist_ok=True)
    if (args.output / "branches.csv").exists():
        raise FileExistsError("Use a new output directory for prepare")
    branches, vertices, radius = load_graph(args.run)
    ref, _, attrs = read_skeleton(args.reference / "morphology_v7")
    tree = cKDTree(ref)
    bits = np.zeros(len(ref), np.uint16)
    layers = []
    for i, directory in enumerate(LAYER_DIRS):
        points, _, _ = read_skeleton(args.reference / directory)
        distance, ix = tree.query(points)
        assert np.all(distance < 0.01), directory
        bits[ix] |= 1 << i
        layers.append(dict(layer=directory, nodes=len(points), exact_matches=len(points),
                           sha256=sha(args.reference / directory / "3")))
    cap = attrs["BranchID"] >= 0
    assert not np.any(cap & (bits > 0))
    labels = np.full(len(ref), -1, np.int8)
    labels[cap], labels[bits > 0] = 0, 1
    summary_rows, samples = [], []
    clock = time.perf_counter()
    for b in branches:
        nodes, points, arc = branch_geometry(b, vertices)
        unique = np.unique(nodes)
        r = radius[unique] / 1000
        row = dict(branch_id=b["id"], length_um=arc[-1] / 1000, node_count=len(unique),
                   edt_all_mean_um=float(r.mean()), edt_all_median_um=float(np.median(r)),
                   edt_all_p75_um=float(np.quantile(r, .75)), original_large=int(b["caliber_class"] == 2))
        assert np.isclose(row["edt_all_median_um"], b["median_radius_nm"] / 1000)
        ix = arc_indices(arc, np.linspace(.1, .9, 16) * arc[-1])
        distance, nearest = tree.query(points[ix, ::-1] + OFFSET_XYZ)
        mapped = labels[nearest]
        for limit in [1000, 1500, 2000]:
            valid = (distance <= limit) & (mapped >= 0)
            frac = valid.mean()
            purity = max(np.mean(mapped[valid] == 0), np.mean(mapped[valid] == 1)) if valid.any() else 0
            label = int(np.mean(mapped[valid]) >= .5) if frac >= .8 and purity >= .9 else -1
            row[f"label_{limit}nm"] = label
            if limit == 1500:
                row.update(reference_coverage=float(frac), reference_purity=float(purity),
                           reference_median_distance_nm=float(np.median(distance)),
                           reference_zone="unknown", reference_capillary_id=-1)
                if label == 0:
                    ids = attrs["BranchID"][nearest[valid & (mapped == 0)]].astype(int)
                    ids, counts = np.unique(ids, return_counts=True)
                    row.update(reference_zone="capillary", reference_capillary_id=int(ids[np.argmax(counts)]))
                elif label == 1:
                    matched_bits = bits[nearest[valid & (mapped == 1)]]
                    major = ((matched_bits & MAJOR_BITS) > 0).mean()
                    transition = ((matched_bits & TRANSITION_BITS) > 0).mean()
                    row["reference_zone"] = "major" if major >= .9 else "transition" if transition >= .9 else "mixed_noncapillary"
        row["pilot_eligible"] = int(arc[-1] >= 8000 and len(unique) >= 5)
        summary_rows.append(row)
    aggregation_seconds = time.perf_counter() - clock
    rng = np.random.default_rng(20261107)
    eligible = np.array([r["pilot_eligible"] for r in summary_rows], bool)
    medians = np.array([r["edt_all_median_um"] for r in summary_rows])
    strata = np.digitize(medians, BINS[1:-1])
    stratum_info = []
    for k in range(len(BINS) - 1):
        population = np.flatnonzero(eligible & (strata == k))
        chosen = np.sort(rng.choice(population, min(args.per_bin, len(population)), replace=False))
        weight = len(population) / len(chosen) if len(chosen) else 0
        stratum_info.append(dict(stratum=k, lower_radius_um=float(BINS[k]),
                                 upper_radius_um=float(BINS[k+1]) if np.isfinite(BINS[k+1]) else None,
                                 population=len(population), selected=len(chosen), weight=weight))
        for i in chosen:
            b = branches[i]
            nodes, points, arc = branch_geometry(b, vertices)
            # Same locations for every method. Even physical arc spacing avoids
            # the anisotropic voxel sampling density of a raw node average.
            ix = np.unique(arc_indices(arc, np.linspace(.15, .85, args.nodes_per_branch) * arc[-1]))
            for j in ix:
                window_nm = max(3000., 1.5 * radius[nodes[j]])
                use = np.flatnonzero(np.abs(arc - arc[j]) <= window_nm)
                if len(use) < 3:
                    use = np.arange(max(0, j-2), min(len(nodes), j+3))
                cloud = points[use] - points[use].mean(0)
                _, singular, directions = np.linalg.svd(cloud, full_matrices=False)
                axis = directions[0]
                row = dict(sample_id=len(samples), branch_id=int(b["id"]), node_id=int(nodes[j]),
                           stratum=k, sample_weight=weight,
                           z_nm=float(points[j, 0]), y_nm=float(points[j, 1]), x_nm=float(points[j, 2]),
                           axis_z=float(axis[0]), axis_y=float(axis[1]), axis_x=float(axis[2]),
                           axis_linearity=float(singular[0] ** 2 / np.sum(singular ** 2)),
                           endpoint_distance_um=float(min(arc[j], arc[-1]-arc[j]) / 1000),
                           cached_edt_um=float(radius[nodes[j]] / 1000))
                samples.append(row)
    table(args.output / "branches.csv", summary_rows)
    table(args.output / "sample_plan.csv", samples)
    full_fits = {}
    for method in ["mean", "median", "p75"]:
        values = np.array([r[f"edt_all_{method}_um"] for r in summary_rows])
        pred, centers, cutoff = fit_two(values)
        full_fits[method] = dict(centers_um=centers, cutoff_um=cutoff,
                                 large_branches=int(pred.sum()),
                                 changes_from_original=int(np.sum(pred != [r["original_large"] for r in summary_rows])))
    manifest = dict(
        created_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        run=str(args.run), reference=str(args.reference), volume=str(args.volume),
        spacing_zyx_nm=SPACING.tolist(), offset_xyz_nm=OFFSET_XYZ.tolist(),
        offset_source="https://bossdb-open-data.s3.amazonaws.com/wei2024/minnie/bv/info",
        coordinate_rule="local ZYX nm reversed to XYZ, then add offset; no fitted transform",
        registration_checks=dict(public_original_mask_blocks=6, compared_voxels=73728,
                                 mismatch_voxels=0,
                                 block_origins_zyx=[[160,600,800],[300,1800,2600],[450,2900,4200],
                                                    [70,400,3500],[550,3200,1200],[220,1400,4500]],
                                 block_shape_zyx=[12,32,32],
                                 note="Independent CloudVolume mip0 comparison performed before this experiment"),
        reference_labels=dict(capillary_nodes=int(cap.sum()), capillary_branch_ids=int(len(np.unique(attrs["BranchID"][cap]))),
                              noncapillary_nodes=int((bits > 0).sum()), unknown_nodes=int((labels < 0).sum()),
                              capillary_noncapillary_overlap=0, layers=layers,
                              caveat="Capillary BranchID export matches paper's 9292 branches. BBs pial identity inferred; anatomy not radius-only ground truth."),
        matching="16 locations at 10-90% branch arc; nearest reference <=1500 nm; >=80% coverage and >=90% binary purity; sensitivity at 1000 and 2000 nm",
        pilot=dict(selection="Seeded random sampling within cached median-radius strata; no anatomical label used",
                   seed=20261107, eligible_branches=int(eligible.sum()), min_length_um=8, min_nodes=5,
                   branches=len({r["branch_id"] for r in samples}), nodes=len(samples), strata=stratum_info,
                   branch_locations=f"{args.nodes_per_branch} equally spaced arc targets at 15-85%, snapped to unique skeleton nodes"),
        full_cached_fits=full_fits, branch_summary_and_matching_seconds=aggregation_seconds,
        preparation_seconds=time.perf_counter()-start,
        input_sha256={str(args.run / name):sha(args.run / name) for name in ["graph.npz", "branches.json", "graph.stage.json"]},
        morphology_sha256=sha(args.reference / "morphology_v7" / "3"),
        script_sha256=sha(Path(__file__)),
        slurm=dict(job_id=os.getenv("SLURM_JOB_ID"), cpus=os.getenv("SLURM_CPUS_PER_TASK"), mem_mb=os.getenv("SLURM_MEM_PER_NODE")))
    dump(args.output / "manifest.json", manifest)
    print(json.dumps(dict(pilot=manifest["pilot"], full_cached_fits=full_fits,
                          matched_labels={str(k):sum(r["label_1500nm"] == k for r in summary_rows) for k in [-1,0,1]},
                          seconds=manifest["preparation_seconds"])), flush=True)


def ray_sections(mask, centre_vox, axis, spacing=SPACING, spokes=32, cap_nm=30000.):
    """First exit of trilinear binary occupancy at 0.5, in a normal plane.

    Both one-sided radii and paired opposite half-widths are recorded. Pairing
    reduces off-centre bias but is not fully centre-invariant for an ellipse.
    A cropped ray or a ray still inside at the search limit invalidates the node.
    """
    from scipy.ndimage import map_coordinates
    axis = axis / np.linalg.norm(axis)
    u = np.cross(axis, [1., 0, 0] if abs(axis[0]) < .9 else [0, 1., 0])
    u /= np.linalg.norm(u)
    w = np.cross(axis, u)
    angle = np.arange(spokes) * np.pi / spokes
    half = np.cos(angle)[:, None] * u + np.sin(angle)[:, None] * w
    directions = np.r_[half, -half]
    step = .5 * float(np.min(spacing))
    distance = np.arange(0, cap_nm + step, step)
    coords = centre_vox + directions[:, None, :] * distance[None, :, None] / spacing
    bounds = ((coords >= 0) & (coords <= np.array(mask.shape)-1)).all(-1)
    occupancy = map_coordinates(mask, coords.reshape(-1, 3).T, order=1,
                                 output=np.float32, mode="constant", cval=-1).reshape(len(directions), -1)
    outside = (occupancy < .5) | ~bounds
    exits = outside.argmax(axis=1)
    valid = outside.any(axis=1) & (exits > 0) & bounds[np.arange(len(directions)), exits]
    if not valid.all():
        return dict(section_valid=0, section_reason="ray_limit_or_volume_boundary", valid_rays=int(valid.sum()))
    a = occupancy[np.arange(len(directions)), exits-1]
    b = occupancy[np.arange(len(directions)), exits]
    radii = distance[exits-1] + step * (a-.5)/(a-b)
    paired = (radii[:spokes] + radii[spokes:]) / 2
    return dict(section_valid=1, section_reason="ok", valid_rays=len(directions),
                xs_short_long_um=float((paired.min()+paired.max())/2000),
                xs_ray_mean_um=float(radii.mean()/1000),
                xs_ray_median_um=float(np.median(radii)/1000),
                xs_paired_median_um=float(np.median(paired)/1000),
                xs_short_um=float(paired.min()/1000), xs_long_um=float(paired.max()/1000),
                xs_elongation=float(paired.max()/paired.min()),
                xs_ray_min_um=float(radii.min()/1000), xs_ray_max_um=float(radii.max()/1000))


def mesh_distance(mask, centre_vox):
    """Exact nearest triangle point of an unsmoothed, local 0.5 isosurface."""
    from skimage.measure import marching_cubes
    import pyvista as pv
    from vtkmodules.vtkCommonCore import reference
    from vtkmodules.vtkCommonDataModel import vtkStaticCellLocator
    clock = time.perf_counter()
    v, f, _, _ = marching_cubes(mask, level=.5, spacing=tuple(SPACING), allow_degenerate=False)
    surface = pv.PolyData(v, np.c_[np.full(len(f), 3), f].ravel())
    locator = vtkStaticCellLocator()
    locator.SetDataSet(surface)
    locator.BuildLocator()
    build_seconds = time.perf_counter() - clock
    closest, cell, sub, d2 = [0., 0., 0.], reference(0), reference(0), reference(0.)
    clock = time.perf_counter()
    locator.FindClosestPoint(centre_vox * SPACING, closest, cell, sub, d2)
    return float(np.sqrt(float(d2))/1000), build_seconds, time.perf_counter()-clock, len(f)


def measure_node(dataset, row):
    import edt
    import fill_voids
    from scipy.ndimage import binary_closing
    start = time.perf_counter()
    centre = np.array([float(row[k]) for k in ["z_nm", "y_nm", "x_nm"]]) / SPACING
    axis = np.array([float(row[k]) for k in ["axis_z", "axis_y", "axis_x"]])
    radius_nm = 1000 * float(row["cached_edt_um"])
    cap_nm = max(8000., 4 * radius_nm + 3000.)
    # Halo exceeds two closing-footprint radii. Retain the global volume edge
    # when present; ray boundary flags prevent treating it as a vessel wall.
    half = np.ceil(cap_nm / SPACING).astype(int) + np.array([2, 6, 6])
    lo = np.maximum(0, np.floor(centre).astype(int)-half)
    hi = np.minimum(dataset.shape, np.ceil(centre).astype(int)+half+1)
    read_clock = time.perf_counter()
    raw = dataset[tuple(slice(a,b) for a,b in zip(lo,hi))] != 0
    read_seconds = time.perf_counter()-read_clock
    prep_clock = time.perf_counter()
    yy, xx = np.ogrid[-2:3, -2:3]
    footprint = ((yy*256)**2 + (xx*256)**2 <= 512**2)[None, :, :]
    padded = np.pad(raw, ((0,0),(2,2),(2,2)), mode="constant")
    closed = binary_closing(padded, structure=footprint)[:,2:-2,2:-2]
    assert not np.any(raw & ~closed)
    prepared, filled = fill_voids.fill(np.ascontiguousarray(closed, dtype=np.uint8),
                                      in_place=False, return_fill_count=True)
    preparation_seconds = time.perf_counter()-prep_clock
    local = centre-lo
    index = np.rint(local).astype(int)
    result = dict(row)
    result.update(crop_voxels=int(raw.size), io_seconds=read_seconds, preparation_seconds=preparation_seconds,
                  local_filled_voxels=int(filled), closing_added_voxels=int(np.count_nonzero(closed & ~raw)),
                  local_edt_um="", mesh_distance_um="", edt_matches_cache=0,
                  mesh_build_seconds=0., mesh_query_seconds=0., edt_seconds=0., section_seconds=0.,
                  mesh_triangles=0, section_valid=0, section_reason="centre_outside", valid_rays=0,
                  **{k+"_um":"" for k in ["xs_short_long", "xs_ray_mean", "xs_ray_median", "xs_paired_median", "xs_short", "xs_long", "xs_ray_min", "xs_ray_max"]},
                  xs_elongation="", total_seconds=0.)
    if prepared[tuple(index)]:
        # Tight central crop is sufficient for the closest wall. No fake caps
        # are added by marching cubes. Check a lower bound on crop-edge distance.
        small_half = np.ceil((radius_nm + 3*SPACING.max()) / SPACING).astype(int)
        lower = np.maximum(0, index-small_half)
        upper = np.minimum(prepared.shape, index+small_half+1)
        small = np.ascontiguousarray(prepared[tuple(slice(a,b) for a,b in zip(lower,upper))])
        small_centre = local-lower
        clock = time.perf_counter()
        local_radius = float(edt.edt(small, anisotropy=tuple(SPACING), black_border=False, parallel=1)[tuple(index-lower)])
        result["edt_seconds"] = time.perf_counter()-clock
        result["local_edt_um"] = local_radius/1000
        result["edt_matches_cache"] = int(abs(local_radius-radius_nm) < .1)
        distance, build, query, triangles = mesh_distance(small, small_centre)
        result.update(mesh_distance_um=distance, mesh_build_seconds=build,
                      mesh_query_seconds=query, mesh_triangles=triangles)
        # Internal crop edges must be farther away than the surface distance.
        for a in range(3):
            if lo[a]+lower[a] > 0:
                assert small_centre[a]*SPACING[a] > distance*1000
            if lo[a]+upper[a] < dataset.shape[a]:
                assert (small.shape[a]-1-small_centre[a])*SPACING[a] > distance*1000
        clock = time.perf_counter()
        result.update(ray_sections(prepared, local, axis, cap_nm=cap_nm))
        result["section_seconds"] = time.perf_counter()-clock
    result["total_seconds"] = time.perf_counter()-start
    return result


def measure(args):
    import h5py
    with (args.output / "sample_plan.csv").open() as f:
        plan = list(csv.DictReader(f))
    target = args.output / "node_measurements.csv"
    done = set()
    if target.exists():
        with target.open() as f:
            done = {int(r["sample_id"]) for r in csv.DictReader(f)}
    pending = [r for r in plan if int(r["sample_id"]) not in done]
    if args.limit:
        # Benchmark spread over radius strata, not just the smallest vessels.
        rng = np.random.default_rng(9021)
        ix = np.sort(rng.choice(len(pending), min(args.limit, len(pending)), replace=False))
        pending = [pending[i] for i in ix]
    clock = time.perf_counter()
    with h5py.File(args.volume, "r", rdcc_nbytes=128*1024**2) as h5, target.open("a", newline="") as f:
        writer = None
        for i, row in enumerate(pending):
            result = measure_node(h5["main"], row)
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=list(result))
                if not done:
                    writer.writeheader()
            writer.writerow(result)
            f.flush()
            if (i+1) % 25 == 0 or i+1 == len(pending):
                print(json.dumps(dict(completed=len(done)+i+1, planned=len(plan),
                                      new_nodes=i+1, wall_seconds=time.perf_counter()-clock,
                                      last_total_seconds=result["total_seconds"],
                                      last_radius_um=result["cached_edt_um"])), flush=True)


def self_check(args):
    # Analytic tube and ellipse checks: physical normal plane, interpolation,
    # anisotropic spacing, axis invariance, off-centre sensitivity, truncation.
    rows = []
    spacing = np.array([400.,100.,100.])
    coords = np.indices((31,181,181))
    for a, b, shift in [(4000.,4000.,0.), (6000.,3000.,0.), (6000.,3000.,800.)]:
        mask = (((coords[1]-90)*spacing[1]/a)**2 + ((coords[2]-90)*spacing[2]/b)**2 <= 1).astype(np.uint8)
        result = ray_sections(mask, np.array([15.,90.,90.+shift/spacing[2]]),
                              np.array([1.,0,0]), spacing, cap_nm=8500)
        assert result["section_valid"]
        if not shift:
            assert abs(result["xs_short_long_um"]-(a+b)/2000) < .12
            assert abs(result["xs_short_um"]-min(a,b)/1000) < .12
            assert abs(result["xs_long_um"]-max(a,b)/1000) < .12
        reverse = ray_sections(mask, np.array([15.,90.,90.+shift/spacing[2]]),
                               np.array([-1.,0,0]), spacing, cap_nm=8500)
        assert np.isclose(reverse["xs_ray_mean_um"], result["xs_ray_mean_um"])
        truncated = ray_sections(mask, np.array([15.,90.,90.]), np.array([1.,0,0]), spacing, cap_nm=1000)
        assert not truncated["section_valid"]
        rows.append(dict(major_radius_um=a/1000, minor_radius_um=b/1000, centre_offset_um=shift/1000, **result))
    # An oblique physical tube on the actual 5:1 anisotropic voxel grid.
    physical = (np.indices((31,101,101)).transpose(1,2,3,0)-[15,50,50])*SPACING
    axis = np.array([1.,2.,3.]); axis /= np.linalg.norm(axis)
    normal = physical-np.sum(physical*axis,axis=-1)[...,None]*axis
    tube = (np.linalg.norm(normal,axis=-1)<=4000).astype(np.uint8)
    result = ray_sections(tube,np.array([15.,50.,50.]),axis,cap_nm=8500)
    assert result["section_valid"]
    assert abs(result["xs_ray_mean_um"]-4.) < .35
    surface_radius,_,_,_ = mesh_distance(tube,np.array([15.,50.,50.]))
    assert abs(surface_radius-4.) < .7  # half of the coarse Z spacing plus XY rounding
    rows.append(dict(geometry="oblique circular cylinder on 1280x256x256 nm grid",
                     true_radius_um=4.,mesh_distance_um=surface_radius,**result))
    args.output.mkdir(parents=True, exist_ok=True)
    dump(args.output / "analytic_checks.json", rows)
    print(json.dumps(rows), flush=True)


def score(y, pred, weights):
    y, pred, weights = np.asarray(y), np.asarray(pred), np.asarray(weights)
    matrix = np.zeros((2,2))
    counts = np.zeros((2,2), int)
    for a in range(2):
        for b in range(2):
            use = (y == a) & (pred == b)
            matrix[a,b], counts[a,b] = weights[use].sum(), use.sum()
    recalls = np.divide(np.diag(matrix), matrix.sum(1), out=np.full(2,np.nan), where=matrix.sum(1)>0)
    precision = matrix[1,1]/matrix[:,1].sum() if matrix[:,1].sum() else 0.
    return dict(n=int(counts.sum()), capillary_n=int(counts[0].sum()), noncapillary_n=int(counts[1].sum()),
                capillary_recall=float(recalls[0]), noncapillary_recall=float(recalls[1]),
                balanced_accuracy=float(np.nanmean(recalls)), noncapillary_precision=float(precision),
                overall_agreement=float(np.trace(matrix)/matrix.sum()),
                confusion_counts=counts.tolist(), confusion_weighted=matrix.tolist())


def refine_matches(args):
    """Allow wide-vessel centreline displacement, with an in-mask path check."""
    import h5py
    import resource
    from scipy.spatial import cKDTree
    start = time.perf_counter()
    branches, vertices, radius = load_graph(args.run)
    ref, _, attrs = read_skeleton(args.reference/"morphology_v7")
    tree = cKDTree(ref)
    bits = np.zeros(len(ref), np.uint16)
    for i,directory in enumerate(LAYER_DIRS):
        points,_,_ = read_skeleton(args.reference/directory)
        distance,ix = tree.query(points)
        assert np.all(distance < .01)
        bits[ix] |= 1 << i
    labels = np.full(len(ref), -1, np.int8)
    labels[attrs["BranchID"] >= 0] = 0
    labels[bits > 0] = 1
    node_ids = []
    for branch in branches:
        nodes,points,arc = branch_geometry(branch,vertices)
        node_ids.extend(nodes[arc_indices(arc,np.linspace(.1,.9,16)*arc[-1])])
    node_ids = np.array(node_ids)
    our = vertices[node_ids]
    distance,nearest = tree.query(our[:,::-1]+OFFSET_XYZ)
    target = (ref[nearest]-OFFSET_XYZ)[:,::-1]
    # A point within the local inscribed-radius sphere is a conservative
    # candidate for the same lumen, even if two centrelines differ by >1.5 um.
    candidate = (distance <= np.maximum(1500.,radius[node_ids])) & (labels[nearest] >= 0)
    use = np.flatnonzero(candidate)
    steps = np.maximum(1,np.ceil(distance[use]/256).astype(int))
    inside = np.ones(len(use),bool)
    read_clock = time.perf_counter()
    with h5py.File(args.volume,"r") as h5:
        volume = h5["main"][:]
    read_seconds = time.perf_counter()-read_clock
    # No closing or filling here: every sampled point on the connecting line
    # must be foreground in the original LCC mask. The volume is never changed.
    path_clock = time.perf_counter()
    for j in range(int(steps.max())+1):
        fraction = np.minimum(j/steps,1.)
        points = our[use] + fraction[:,None]*(target[use]-our[use])
        index = np.rint(points/SPACING).astype(int)
        bounded = ((index>=0)&(index<np.array(volume.shape))).all(1)
        clipped = np.clip(index,0,np.array(volume.shape)-1)
        inside &= bounded & (volume[tuple(clipped.T)] != 0)
    del volume
    valid = np.zeros(len(node_ids),bool)
    valid[use[inside]] = True
    path_seconds = time.perf_counter()-path_clock
    rows = []
    for i,branch in enumerate(branches):
        part = slice(i*16,(i+1)*16)
        good = valid[part]
        mapped = labels[nearest[part]]
        coverage = good.mean()
        purity = max(np.mean(mapped[good] == 0),np.mean(mapped[good] == 1)) if good.any() else 0
        label = int(np.mean(mapped[good]) >= .5) if coverage >= .8 and purity >= .9 else -1
        zone = "unknown"
        capid = -1
        if label == 0:
            zone = "capillary"
            ids,counts = np.unique(attrs["BranchID"][nearest[part][good & (mapped == 0)]].astype(int),return_counts=True)
            capid = int(ids[np.argmax(counts)])
        elif label == 1:
            matched = bits[nearest[part][good & (mapped == 1)]]
            major = np.mean((matched & MAJOR_BITS)>0)
            transition = np.mean((matched & TRANSITION_BITS)>0)
            zone = "major" if major >= .9 else "transition" if transition >= .9 else "mixed_noncapillary"
        rows.append(dict(branch_id=branch["id"],label_adaptive=label,reference_zone_adaptive=zone,
                         reference_capillary_id_adaptive=capid, adaptive_coverage=float(coverage),
                         adaptive_purity=float(purity),adaptive_median_distance_nm=float(np.median(distance[part]))))
    table(args.output/"reference_matches.csv",rows)
    result = dict(rule="Nearest reference point <= max(1500 nm, cached local EDT radius); every <=256 nm step connecting skeletons inside unmodified LCC mask; >=80% branch coverage, >=90% binary purity",
                  label_counts={str(k):sum(r["label_adaptive"] == k for r in rows) for k in [-1,0,1]},
                  zone_counts={k:sum(r["reference_zone_adaptive"] == k for r in rows) for k in ["capillary","major","transition","mixed_noncapillary","unknown"]},
                  node_candidates=int(candidate.sum()), candidate_paths_all_foreground=int(inside.sum()),
                  volume_read_seconds=read_seconds, path_check_seconds=path_seconds,
                  total_seconds=time.perf_counter()-start, max_rss_gib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**2,
                  caveat="Automatic correspondence, not manually validated branch-to-branch ground truth. Retain the fixed-distance comparison as a sensitivity analysis.")
    dump(args.output/"registration_refinement.json",result)
    print(json.dumps(result),flush=True)


def summarize(args):
    from collections import Counter, defaultdict
    from sklearn.metrics import roc_auc_score, average_precision_score
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def read(path):
        with path.open() as f:
            rows = list(csv.DictReader(f))
        for row in rows:
            for key, value in row.items():
                try:
                    row[key] = float(value) if value else np.nan
                except ValueError:
                    pass
        return rows

    def col(rows, key, dtype=float):
        return np.array([r[key] for r in rows], dtype=dtype)

    manifest = json.loads((args.output/"manifest.json").read_text())
    branches = read(args.output/"branches.csv")
    reference = {int(r["branch_id"]):r for r in read(args.output/"reference_matches.csv")}
    for row in branches:
        row.update(reference[int(row["branch_id"])])
    by_id = {int(r["branch_id"]):r for r in branches}
    nodes = read(args.output/"node_measurements.csv")
    plan = read(args.output/"sample_plan.csv")
    assert len({r["sample_id"] for r in nodes}) == len(nodes)
    assert {r["sample_id"] for r in nodes} == {r["sample_id"] for r in plan}
    groups = defaultdict(list)
    for row in nodes:
        row["comparison_valid"] = int(row["section_valid"] == 1 and row["edt_matches_cache"] == 1
                                      and row["axis_linearity"] >= .75)
        groups[int(row["branch_id"])].append(row)
    pilot_rows = []
    for bid, group in sorted(groups.items()):
        valid = [r for r in group if r["comparison_valid"]]
        row = dict(by_id[bid])
        row.update(branch_id=bid, sample_weight=group[0]["sample_weight"],
                   planned_nodes=len(group), valid_nodes=len(valid),
                   usable=int(len(valid) >= 3 and len(valid) >= .75*len(group)),
                   median_elongation=float(np.median(col(valid,"xs_elongation"))) if valid else 0,
                   median_endpoint_radius_ratio=float(np.median(col(valid,"endpoint_distance_um")/col(valid,"cached_edt_um"))) if valid else 0)
        for method in NODE_METHODS:
            for agg in ["mean","median"]:
                row[f"{method}_{agg}_um"] = float(getattr(np,agg)(col(valid,f"{method}_um"))) if valid else 0
        pilot_rows.append(row)
    table(args.output/"pilot_branches.csv",pilot_rows)
    pilot = [r for r in pilot_rows if r["usable"]]
    records, ranking = [], []

    def rank(population, method, values, labels, weights, zones):
        for category in ["all","major","transition"]:
            use = labels >= 0
            if category != "all":
                use &= (labels==0)|(zones==category)
            ranking.append(dict(population=population,method=method,reference_group=category,
                                n=int(use.sum()),
                                roc_auc=float(roc_auc_score(labels[use],values[use],sample_weight=weights[use])),
                                average_precision=float(average_precision_score(labels[use],values[use],sample_weight=weights[use]))))

    def record(population, method, rule, y, pred, weight, cutoff, centers, category="all", matching="adaptive"):
        records.append(dict(population=population,method=method,rule=rule,reference_group=category,
                            matching_rule=matching,cutoff_um=cutoff,centers_um=centers,**score(y,pred,weight)))

    for agg in ["mean","median","p75"]:
        values = col(branches,f"edt_all_{agg}_um")
        learned,centers,cutoff = fit_two(values)
        rank("full_cached",f"edt_all_{agg}",values,col(branches,"label_adaptive",int),
             np.ones(len(branches)),col(branches,"reference_zone_adaptive",object))
        for rule,pred,cut in [("kmeans2",learned,cutoff),("fixed_3.5um",values>3.5,3.5)]:
            for matching in ["adaptive","1000nm","1500nm","2000nm"]:
                label = col(branches,"label_"+matching,int)
                valid = label >= 0
                record("full_cached",f"edt_all_{agg}",rule,label[valid],pred[valid],np.ones(valid.sum()),cut,centers,matching=matching)
                if matching == "adaptive":
                    zone = col(branches,"reference_zone_adaptive",object)
                    for category in ["major","transition"]:
                        use = valid & ((label==0)|(zone==category))
                        record("full_cached",f"edt_all_{agg}",rule,label[use],pred[use],np.ones(use.sum()),cut,centers,category)

    methods = [f"{m}_{a}" for m in NODE_METHODS for a in ["mean","median"]]
    methods += ["edt_all_mean","edt_all_median","edt_all_p75"]
    label = col(pilot,"label_adaptive",int)
    zone = col(pilot,"reference_zone_adaptive",object)
    weights = col(pilot,"sample_weight")
    for method in methods:
        values = col(pilot,f"{method}_um")
        learned,centers,cutoff = fit_two(values,weights)
        rank("paired_pilot",method,values,label,weights,zone)
        for rule,pred,cut in [("kmeans2",learned,cutoff),("fixed_3.5um",values>3.5,3.5)]:
            for category in ["all","major","transition"]:
                use = label >= 0
                if category != "all":
                    use &= (label==0)|(zone==category)
                record("paired_pilot",method,rule,label[use],pred[use],weights[use],cut,centers,category)
            # This stricter matching policy illustrates correspondence sensitivity.
            strict = col(pilot,"label_1500nm",int)
            use = strict >= 0
            record("paired_pilot",method,rule,strict[use],pred[use],weights[use],cut,centers,matching="1500nm")
    dump(args.output/"scores.json",records)
    table(args.output/"ranking_scores.csv",ranking)
    table(args.output/"scores.csv",[{k:v for k,v in r.items() if k not in ["confusion_counts","confusion_weighted","centers_um"]} for r in records])
    phases = ["io_seconds","preparation_seconds","edt_seconds","mesh_build_seconds","mesh_query_seconds","section_seconds"]
    timing_columns = phases+["total_seconds"]
    timings = {k:float(col(nodes,k).sum()) for k in timing_columns}
    weighted = {k:float(np.average(col(nodes,k),weights=col(nodes,"sample_weight"))) for k in timing_columns}
    measured_phases = sum(weighted[k] for k in phases)
    # The cost of measuring every node must account for branch node counts,
    # not reuse the branch-weighted sample distribution for 2 million nodes.
    all_node_estimate = sum(g[0]["sample_weight"]*by_id[bid]["node_count"]*
                            np.mean([sum(r[k] for k in phases) for r in g]) for bid,g in groups.items())
    mismatch = np.abs(col(nodes,"local_edt_um")-col(nodes,"cached_edt_um"))
    summary = dict(
        full_branches=len(branches),pilot_planned_branches=len(pilot_rows),pilot_usable_branches=len(pilot),
        pilot_nodes=len(nodes),valid_nodes=sum(r["comparison_valid"] for r in nodes),
        quality=dict(edt_matches_cache=int(col(nodes,"edt_matches_cache").sum()),
                     ray_sections_valid=int(col(nodes,"section_valid").sum()),
                     axis_linearity_at_least_075=int((col(nodes,"axis_linearity")>=.75).sum()),
                     edt_absolute_difference_um_quantiles=dict(zip(["0","50","90","99","100"],np.nanquantile(mismatch,[0,.5,.9,.99,1]).tolist())),
                     invalid_reason_counts=dict(Counter(r["section_reason"] for r in nodes if r["section_valid"]!=1))),
        matched_full_counts={str(k):int(v) for k,v in Counter(col(branches,"label_adaptive",int)).items()},
        matched_pilot_counts={str(k):int(v) for k,v in Counter(label).items()},
        matched_pilot_zone_counts=dict(Counter(zone)),
        timing_seconds=timings,population_weighted_seconds_per_node=weighted,
        time_estimates=dict(six_nodes_per_eligible_branch_minutes=measured_phases*6*manifest["pilot"]["eligible_branches"]/60,
                            every_node_of_eligible_branches_hours=float(all_node_estimate/3600),
                            warning="Linear single-process estimates of measured phases, not completed runs. Locality and pilot sampling affect cost. Shared junctions can be counted in multiple branches. Excludes one-time imports and other unaccounted overhead; mesh rebuilt per node."),
        mask_preparation="Local physical closing 512 nm with halo, then fill_voids. Cached EDT agreement required for scoring. Original mask untouched.",
        mesh="Nearest point on unsmoothed marching-cubes 0.5 triangles; internal crop-edge lower bound checked. Not nearest mesh vertex or a global EDT.",
        cross_sections="32 opposite ray pairs, step 128 nm, trilinear occupancy 0.5 first exit. Short/long are sampled chord half-widths, not fitted ellipse semiaxes. Cropped/capped rays rejected.",
        limitations=["Exploratory pilot; no held-out performance claim or annotation-based threshold fitting.",
                     "Anatomical transition zones are defined using topology, not exclusively size.",
                     "Automatic skeleton correspondence is gated by an in-mask connecting path, coverage and purity, but is not manually verified; distance sensitivity is included.",
                     "Branch definitions differ; multiple pipeline branches can match one human branch.",
                     "Pilot covers branches >=8 um and >=5 nodes. Inverse stratum weights do not correct quality-dependent exclusions.",
                     "Six interior locations per branch; full-node and same-location EDT controls separate sampling changes from radius changes.",
                     "Branch junctions can widen cross-sections. Centreline offset and coarse Z spacing affect radial measurements. Production defaults unchanged."],
        threshold_independent_ranking=ranking,
        script_sha256=sha(Path(__file__)))
    dump(args.output/"summary.json",summary)
    display = ["cached_edt_median","cached_edt_mean","mesh_distance_median","mesh_distance_mean",
               "xs_short_long_median","xs_short_long_mean","xs_ray_mean_median","xs_ray_mean_mean",
               "xs_ray_median_median","xs_ray_median_mean","xs_paired_median_median","xs_paired_median_mean"]
    names = [m.replace("cached_edt","EDT").replace("mesh_distance","Mesh").replace("xs_short_long","Short/long avg")
             .replace("xs_ray_mean","Ray mean").replace("xs_ray_median","Ray median")
             .replace("xs_paired_median","Paired median").replace("_"," → ") for m in display]
    fig,axes = plt.subplots(2,2,figsize=(17,13),constrained_layout=True)
    for ax,rule in zip(axes[0],["kmeans2","fixed_3.5um"]):
        selected = [next(r for r in records if r["population"]=="paired_pilot" and r["method"]==m
                         and r["rule"]==rule and r["reference_group"]=="all" and r["matching_rule"]=="adaptive") for m in display]
        arr = 100*np.array([[r[k] for k in ["capillary_recall","noncapillary_recall","balanced_accuracy"]] +
                            [next(x["roc_auc"] for x in ranking if x["population"]=="paired_pilot"
                                  and x["method"]==r["method"] and x["reference_group"]=="all")] for r in selected])
        ax.imshow(arr,vmin=0,vmax=100,cmap="YlGnBu",aspect="auto")
        for i in range(len(arr)):
            for j in range(4):
                ax.text(j,i,f"{arr[i,j]:.1f}",ha="center",va="center",color="white" if arr[i,j]>65 else "black")
        ax.set_xticks(range(4),["Capillary recall","Non-capillary recall","Balanced accuracy","ROC AUC ×100"],rotation=20)
        ax.set_yticks(range(len(names)),names)
        ax.set_title("Independent 2-class KMeans" if rule=="kmeans2" else "Fixed radius cutoff: 3.5 µm")
    ax=axes[1,0]
    colors={"capillary":"#4a9f67","major":"#d54e43","transition":"#e6a335","mixed_noncapillary":"#935cb5","unknown":"#aaaaaa"}
    for name in sorted(set(zone)):
        group = [r for r in pilot if r["reference_zone_adaptive"]==name]
        ax.scatter(col(group,"cached_edt_median_um"),col(group,"xs_short_long_median_um"),s=16,alpha=.6,
                   label=f"{name} (n={len(group)})",color=colors[name])
    limit=max(col(pilot,"cached_edt_median_um").max(),col(pilot,"xs_short_long_median_um").max())*1.03
    ax.plot([0,limit],[0,limit],color="black",lw=1)
    ax.axvline(3.5,color="gray",ls=":"); ax.axhline(3.5,color="gray",ls=":")
    ax.set(xlabel="Same-location EDT median radius (µm)",ylabel="Short/long average → branch median (µm)",
           title="Paired branch measurements; colors are reference anatomy")
    ax.legend(fontsize=9)
    ax=axes[1,1]
    ax.barh(["Read crop","Close / fill crop","Local EDT check","Build local mesh + locator","Mesh query","64-ray cross-section"],
            [timings[k] for k in phases],color="#487da1")
    ax.set(xlabel="Total measured seconds",title=f"Pilot cost: {len(nodes):,} nodes; all methods share crops")
    fig.suptitle(f"Exploratory radius comparison with How annotations\n{len(pilot):,} usable branches; inverse radius-stratum weights; identical valid locations",fontsize=16)
    fig.savefig(args.output/"comparison.png",dpi=160)
    fig.savefig(args.output/"comparison.pdf")
    plt.close(fig)
    print(json.dumps(summary),flush=True)
    for row in records:
        if row["reference_group"]=="all" and row["matching_rule"]=="adaptive":
            print(json.dumps({k:v for k,v in row.items() if k not in ["confusion_counts","confusion_weighted"]}),flush=True)


def main():
    root = research_path('paper')
    shared = research_path('shared')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["prepare","measure","summarize","self-check","refine-matches"])
    parser.add_argument("--run", type=Path, default=shared/"pipeline-thinning/mouse_full_caliber")
    parser.add_argument("--reference", type=Path, default=root/"javier_annotations")
    parser.add_argument("--volume", type=Path, default=shared/"mouse-full/mouse_full_lcc.h5")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--per-bin",type=int,default=64)
    parser.add_argument("--nodes-per-branch",type=int,default=6)
    parser.add_argument("--limit",type=int,default=0)
    args=parser.parse_args()
    {"prepare":prepare,"measure":measure,"summarize":summarize,"self-check":self_check,
     "refine-matches":refine_matches}[args.mode](args)


if __name__ == "__main__":
    main()
