# VesselEMPy

Repository, Python package and terminal command: **VesselEMPy**. Use
`import VesselEMPy`, `python -m VesselEMPy`, or the installed `VesselEMPy` command.
For an existing Vessel2Graph installation, follow the [migration guide](docs/MIGRATION.md).

**A graph-based segmentation toolbox for blood vessel volumes.**

VesselEMPy turns volumetric vessel masks into sparse graphs that can be explored,
measured, and mapped back into the original volume. It is designed for EM vascular
analysis, where selecting a vessel by its connections can be more useful than selecting
whatever happens to fall inside a spatial region.

![Vessel mask converted to a skeleton and then a sparse graph](images/workflow_chart.png)

## The idea: work on the graph, return to the volume

A vessel network contains both geometry and connectivity. Skeletonization provides a
compact representation on which branches, radii, and neighborhood relationships can be
computed. Those attributes then drive dense voxel assignment and visualization.

The goal is to make vascular analysis **topology-aware, customizable, and reproducible**:

- Select connected branches without including unrelated vessels that happen to lie nearby.
- Group vessels by geometric attributes and inspect their position within the network.
- Reuse one saved skeleton and graph for multiple segmentation questions.
- Keep input selection, physical spacing, processing choices, and outputs explicit.

The packaged pipeline carries this original approach into configurable, reusable stages.
It generates a skeleton by topological thinning (the default: loops are preserved and no
caliber-dependent parameter is needed) or with [Kimimaro](https://github.com/seung-lab/kimimaro),
loads a saved skeleton, and can estimate TEASAR settings from the binary input itself.

## Explore the vessel network

The following figures are retained from the original Vessel2Graph showcase. They
illustrate the available operations; they are not new benchmarks of the packaged version.

### Segment by branch

![Topological branch segmentation and selection of a junction neighborhood](images/segment_by_branch.png)

Assign separate IDs to topological branches and inspect the branches surrounding a
junction. This makes it possible to highlight the connected structures of interest
without selecting nearby, unrelated portions of the volume.

**Configuration:** `segment.attribute: branch`.

### Segment by vessel size

![Caliber-based segmentation highlighting larger penetrating vessels](images/segment_by_branch_size.png)

Group branches by their median skeleton radius to distinguish larger and smaller
vessels. The original example shows how this can highlight penetrating vessels in a
MICrONS volume. Size classes describe geometry; they do not independently identify
arteries, veins, or biological vessel types.

**Configuration:** `segment.attribute: label`; `graph.radius_clusters` sets the requested
number of size groups. Radius can also be exported directly with `segment.attribute: radius`.

### Segment by network distance from larger vessels

![Successive branch-neighborhood layers around the largest vessel group](images/segment_by_distance.png)

Follow the network outward from the largest caliber group to inspect successive layers
of connected branches. Distance here is measured in **branch-graph hops**, not straight-line
or physical path distance. The stored convention is one-based: largest-group branches
start at 1, while unreachable branches are 0.

**Configuration:** `segment.attribute: dist_from_largest`.

### Project custom branch classes and export precomputed data

An existing `segment.attribute: branch` run can be reused for any categorical
branch grouping. Supply a CSV with `branch_id,class_id` (positive integer classes,
one row per branch; optional `class_name`) and use a new destination:

```sh
python -m VesselEMPy project-classes \
  --source-run runs/mouse_branch \
  --class-table branch_classes.csv \
  --destination runs/mouse_classes \
  --attribute-name vessel_class --precomputed
```

This adds the attribute to a copy of `graph.npz`, writes `segmentation.h5`, and
optionally exports a local Neuroglancer precomputed segmentation with class names
and per-class skeletons. Projection is an exact lookup through the existing
branch-ID volume, preserving its foreground and branch boundaries. It verifies
source artifact hashes and full input-mask coverage. No class-order dust filtering
is applied. Shared junctions have sparse attribute 0 because they have no single
branch owner; the dense mask remains fully assigned by the saved ownership map.

Use `--projection-workers 4` inside a CPU allocation to parallelize tile reads,
class lookup, and compression. Workers write disjoint precomputed chunks and
return compressed HDF5 chunks to one writer; they never write concurrently to
the same HDF5 file. The default remains the original serial exporter. Set native
library thread limits such as `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1`
when using process workers, and select the count by measurement within the job's
CPU budget. `VesselEMPy.class_projection.project_class_variants` can export several
tables together, sharing input reads and mask validation. No nearest-seed
calculation is needed when the skeleton and saved branch ownership are unchanged.

Use `--expected-graph-sha256 HASH` to bind a table to its source graph,
`--legend class_legend.json` for class descriptions/colors, and
`--voxel-offset-xyz X Y Z` for a known global origin in XYZ **voxels**. The default
origin is crop-local. HDF5 retains ZYX axes; precomputed uses XYZ. Export does not
host or publish the data. Classification algorithms supply the table separately;
geometric candidate groups do not independently establish arterial/venous identity.

### Experimental cleanup of studs on a saved skeleton

For a saved thinning run, an optional postprocessor compares a terminal chain's
**straight-line endpoint-to-junction distance** with the existing radius-relative
pruning threshold. It preserves the source factor, transverse-width calculation,
voxel rounding allowance and protected-tip setting. Ordinary thinning defaults
remain unchanged.

```sh
python -m VesselEMPy prune-studs \
  --source-run runs/original_thinning \
  --destination runs/stud_cleanup
```

Add `--offset-xyz-nm X Y Z` for a known physical XYZ origin; the default uses
local coordinates. The source run must contain
`skeleton.npz`, `resolved-config.yaml` and `skeleton-thinning.json`. The runner
recreates the recorded mask preparation for width sampling and verifies its voxel
counts. Slab preparation currently requires a closing footprint one voxel thick
in Z. Full-mask memory is still required; use a suitable compute allocation.

Outputs include a cleaned `skeleton.npz`, original-to-new node mapping, removal
log, topology checks, and `precomputed_skeletons/`: segment **1** is the retained
skeleton and segment **2** shows removed studs with their attachment nodes.
Junction-to-junction paths and vessel cycles are not pruning candidates. The
command does not contract junctions, refit classifications or update dense volume
labels. Rebuild downstream branch measurements before projecting new labels from
the cleaned skeleton.

### Reuse morphology calculations

`VesselEMPy.morphology` provides branch geometry measurements, chord/PCA axes,
undirected orientation encoding, feature normalization and experimental spatial
grouping. `VesselEMPy.context_postprocessing` contains the explicit component and
connector rules used by the research drivers. These APIs take supplied data and
do not depend on manuscript folders or annotation files.

The dated classification, benchmark and figure drivers remain in `scripts/` for
reproducibility. See the [script inventory](docs/RESEARCH_SCRIPTS.md) for package
APIs, configurable research roots, optional dependencies and remaining limitations.

## New: estimate TEASAR parameters from the volume

A useful graph starts with a useful skeleton. Manually tuning tracing parameters can
become a substantial part of the work, especially when segmentation defects create
false branches or displace junctions. VesselEMPy now includes an experimental route
from **binary mask and physical spacing to a proposed TEASAR parameter set**.

```mermaid
flowchart LR
    A[Binary mask + physical spacing] --> B[Optional closing / enclosed-hole filling]
    B --> C[Distance transform + sampled transverse profiles]
    C --> D[Estimate scale, const and PDRF settings]
    D --> E[Trace the prepared mask]
    E --> F[Branch graph and volume segmentation]
```

The estimator measures interior distance and transverse extent, then derives `scale`,
`const`, `pdrf_exponent`, and `pdrf_scale`. It saves the measurements and a candidate
configuration. **No accepted skeleton is used to derive these parameters.** Saved
skeletons serve as evaluation references only.

Preparation is explicit: optional physical-radius binary closing can repair narrow
surface clefts that ordinary enclosed-hole filling cannot reach. The prepared mask is
used for **both parameter estimation and skeletonization**, while the original is retained.

In the macaque development example, a 1024 nm closing radius removed a visible surface
cleft. The resulting skeleton eliminated a false terminal branch and correctly
redistributed a thick junction region among its three adjoining branches, according to
visual review of the mask and branch overlays. The accepted result has 11 branches in
one connected component. This is a promising inspected example, not a general accuracy claim.

**Current scope:** the four tracing parameters are measurement-derived; closing radius
is still user-selected. Mixed-caliber generalization and Linux cluster execution remain
next evaluation steps. See the [method and evidence](docs/PHASE2_BINARY_ONLY.md).

## A reusable pipeline

| Stage | Saved result |
|---|---|
| Estimate | Measurements, prepared mask, candidate configuration |
| Skeletonize | Physical-coordinate skeleton and radii |
| Build graph | Branch paths, connectivity, size classes, metrics |
| Assign volume | Dense branch, caliber, radius, or graph-distance values |
| Inspect | Neuroglancer layers and branch-wise comparisons |

YAML configs replace editing parameters inside a script. Stage fingerprints support
resuming compatible work; separate output directories preserve experiments. Input label
selection and anisotropic spacing are explicit. Disconnected components are retained;
proximity alone does not trigger automatic joining.

Graph analysis is sparse, but current preparation and tracing still allocate full-volume
arrays. Large datasets require appropriate memory, typically on a compute cluster.
The original large-volume runtime claims have not been re-benchmarked for this version.

## Get started

Use an isolated Python 3.11 environment in the repository root:

```sh
python -m pip install -e ".[test]" -c requirements-core.txt
```

Copy `configs/example.yaml` to `configs/default.local.yaml` and set the HDF5 path,
selected labels, **ZYX voxel spacing in nanometers**, output directory, and memory budget.
Then, using the example output directory:

```sh
python -m VesselEMPy estimate --config config.yaml
python -m VesselEMPy graph --config runs/dataset/estimation-volume-v2/candidate.yaml
```

For explicitly selected preparation, add `--fill-holes --closing-radius-nm VALUE` to
`estimate`. The macaque experiment used 1024 nm; this is not a universal default.
Use the generated candidate config for subsequent stages so tracing uses the prepared mask.

For dense segmentation, select `segment.attribute` in the config before estimation,
then run `segment` using the generated candidate. Install `".[view]"` with the same
constraints to inspect saved outputs in Neuroglancer.

[Installation and commands](docs/QUICKSTART.md) · [Pipeline settings](docs/PIPELINE.md) ·
[Visualization](docs/VISUALIZATION.md) · [Cluster handoff](docs/CLUSTER_HANDOFF.md)

## Current scope

Saved-run projection and experimental morphology/context analysis are available.
The manuscript's frozen mouse example remains a dataset-specific geometric grouping;
transfer to other volumes and biological vessel identification require evaluation.
The complete dated classification recipe is a research driver, with its assumptions
listed in the [script inventory](docs/RESEARCH_SCRIPTS.md). Release metadata and
redistributable examples remain tracked in the publication notes.

The original figures and source lineage are recorded in [image provenance](images/README.md)
and [project context](docs/PROJECT_CONTEXT.md). Publication preparation, including
reproducible examples, licensing and citation metadata, is tracked in
[the publication notes](docs/PUBLICATION.md).
