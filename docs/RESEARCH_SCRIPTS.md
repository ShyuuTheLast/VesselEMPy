# Research scripts and package boundaries

The December 3 cleanup brings saved-run utilities and reusable calculations into
the installed package. Historical experiment drivers remain in the source tree
and source distribution. Wheels contain `VesselEMPy`, including the public CLI;
they do not require the `scripts/` directory.

## Installed functionality

| Operation | Package entry point | Historical driver |
|---|---|---|
| Project branch classes to HDF5/precomputed | `VesselEMPy project-classes`; `attributes.project_classes` | `project_*classification.py` |
| Project multiple tables with shared reads | `class_projection.project_class_variants` | `project_upper_context_volumes.py`, `project_lower_cleanup.py` |
| Clean terminal studs in a saved run | `VesselEMPy prune-studs`; `saved_cleanup.prune_saved_studs` | `prune_saved_studs.py` is a compatibility wrapper |
| Branch measurements and local direction | `morphology.geometric_features`, `quarter_vector`, `branch_axes` | `analyze_morphology_by_annotation.py`, `cluster_orientation_morphology.py` |
| Undirected orientation and normalization | `morphology.tensor_coordinates`, `orientation_block`, `standardize` | `cluster_*morphology.py` |
| Experimental spatial subdivision | `morphology.spatial_feature_matrix`, `spatial_hierarchy` | `classify_spatial_vessels.py` |
| Explicit component/connector rules | `context_postprocessing.upper_context_labels`, `morphology_context_labels` | `postprocess_upper_classes.py`, `project_cc_morphology_context.py` |
| Numeric tables, JSON and profiling | `analysis_io`, `profiling` | Shared helpers formerly imported from whole experiment scripts |

All module names above are under `VesselEMPy`. Geometry functions accept physical
ZYX micrometers and radii in micrometers. `branch_axes(ids, run)` reads saved
nanometer coordinates and converts to micrometers. The spatial hierarchy receives
radius, alignment and depth explicitly; its experiment uses Y as a crop-specific
depth proxy. Geometric groups are not anatomical identities or flow estimates.

The extraction preserves the existing formulas and model settings. Stud cleanup
retains source vertices/radii and component/cycle counts, writes an original-node
mapping, and exports retained and removed skeletons. It now also preserves isolated
vertices in the display export. The original `scripts/prune_saved_studs.py
--source-run ... --output ...` command continues to work.

## Configure research data

The main CLI continues to use `--config`. Dated scripts use a separate optional
`configs/research.local.yaml`, excluded from Git and distributions. Copy
`configs/research.example.yaml` and set:

| Root | Contents | Environment override |
|---|---|---|
| `paper` | Historical manuscript inputs, `javier_annotations/`, historical `analysis/` | `VESSELEMPY_PAPER_ROOT` |
| `shared` | `pipeline-thinning/`, `mouse-full/`, historical `paper_figures/` | `VESSELEMPY_SHARED_ROOT` |
| `analysis` | Current experiments, including `lower_cleanup_final_2026-11-08/` | `VESSELEMPY_ANALYSIS_ROOT` |

Relative YAML paths resolve against that file. Environment overrides take
precedence. Set `VESSELEMPY_RESEARCH_CONFIG` to select a config from another working
directory. With no config, roots default to `research-data/paper`,
`research-data/shared` and `research-data/shared/paper_analysis` beneath the working
directory. No data are bundled or downloaded.

Historical scripts retain their dated subdirectory names and experimental
assumptions. Root configurability does not make these recipes dataset-independent.
Use an explicit new `--output` under the current analysis root whenever supported;
check drivers with fixed output names before running them. Keep original data and
accepted exports unchanged.

## Optional environments

Core morphology and projection use the normal package dependencies. Plotting uses
`.[plot]`. UMAP experiments use `.[analysis]`; offscreen paper rendering uses
`.[figures]`. Install extras with `-c requirements-core.txt` to preserve the core
stack. The earlier `.tools/analysis-highdim` target remains a supported local
fallback for historical UMAP drivers. Resource benchmarks using `measured()`
require Unix `resource` accounting.

## Scripts intentionally retained as experiments

- `compare_radius_methods.py`, `analyze_*`, `inspect_*`, `test_upper_seed_depth.py`
  and `probe_junction_centroids.py` perform diagnostics, annotation comparisons
  and exploratory measurements. They are not automatic production stages.
- `cluster_*morphology.py`, `classify_spatial_vessels.py` and
  `compare_cleaned_classification.py` fit and compare alternative geometric
  models. Their reusable calculations now live in the package; the experiments
  retain frozen-fit, scoring and plotting orchestration.
- `project_lower_cleanup.py` and related context drivers reproduce specific saved
  examples, with expected graph hashes, crop offsets, selected components and
  intermediate files. A general end-to-end morphology CLI still needs an explicit
  recipe/configuration contract and transfer validation.
- `benchmark_class_projection.py` preserves the matched cached-export benchmark
  workload. It is not an end-to-end pipeline benchmark.
- `scripts/paper_figures/` contains the earlier figure-generation workflows.
  These are historical sources, not a complete build of the latest manuscript.
- Baseline, candidate-evaluation and environment scripts remain development tools.

The older sibling `bloodvessel/` folder is not a Git checkout. Its GPU erosion/GMM,
dusting, shell recovery and thinning experiments should remain historical inputs.
The package already replaces much of that workflow. In particular, the old
Gaussian-intersection helper has a documented sign error; do not promote that
script unchanged. See [the radius source audit](PHASE2_RADIUS_SOURCE_AUDIT.md).
The hard-coded precomputed meshing scripts are also not portable package commands.

## Remaining publication work

Licensing/upstream attribution, final citation metadata and redistribution terms
for examples remain unresolved. The coordinate-anchor source/drain prototype is
not a packaged API and was removed from the latest manuscript demonstration.
These are separate from synchronizing the source repository; no license, release
tag, scientific rerun or biological validation is implied by this cleanup.
