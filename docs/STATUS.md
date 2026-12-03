# Status — 2026-12-03

## Repository cleanup and synchronization

The user requested cleanup and synchronization of the existing VesselEMPy GitHub
repository (local directory still named Vessel2Graph). At review, local `main` and
GitHub `main` shared base commit `f846a87`; substantial November source changes
were uncommitted. The sibling `bloodvessel/` directory contains older experiments
and data, not a Git checkout.

The cleanup includes categorical branch-class projection (serial, parallel and
multi-table), explicit context postprocessing, and the saved-skeleton stud cleanup
work developed in November. The saved-run runner is now `VesselEMPy prune-studs`,
with the original script retained as a wrapper. Reusable morphology, orientation,
normalization and spatial-subdivision functions moved from experiment scripts into
`VesselEMPy.morphology`; shared table/JSON/profiling helpers also moved into the
package. Formulas, model settings and production tracing defaults are preserved.
The cleanup display export now retains isolated skeleton vertices.

Dated experiments remain source scripts with their dataset-specific assumptions
listed in [the script inventory](RESEARCH_SCRIPTS.md). Machine paths are replaced
by configurable research roots; this checkout retains its original locations in
ignored `configs/research.local.yaml`. Large data and environments remain excluded.
README/quickstart and package metadata are updated, source-distribution contents
are explicit, and GitHub Actions checks tests plus package installation.

Validation: the baseline had 68 passing tests; the completed cleanup has **82 passed,
3 optional-viewer tests skipped**. `pip check` reports no broken requirements. The
wheel and source archive build successfully and exclude local configs, research
data and environments. Both installed CLI entry points and the extracted modules
work outside the checkout; six original research drivers import against that wheel.
Eight extracted calculation/model functions have identical syntax trees apart from
their public names. `git diff --check` and the candidate-source path/credential scan
pass. No production data, accepted geometry, class table, volume or manuscript was
recomputed or modified. The source update targets the existing GitHub `main` branch;
no versioned release or ownership transfer is part of this synchronization.

## Frozen research state

Current manuscript: `manuscript_revision_2026-12-01/` under the configured analysis
root, `VesselEMPy_manuscript_2026-12-01_fig4_benchmark_param_rationale.docx` and PDF.
The four approved wording corrections follow the Figure 4B/matched-export update.
Figure 4B shows the frozen 689 penetrating branches; the earlier coordinate
source/drain visualization is not the current demonstration.

Accepted mouse example: `lower_cleanup_final_2026-11-08/`, visually accepted on
November 9. Raw branch counts for IDs 1/2/3/4/6 are 11724/90/54/689/480; manuscript
views pool class 6 into capillary-like class 1. Earlier experiments are preserved.
Junction merging and further classification tuning remain deferred. This acceptance
is visual and dataset-specific; it does not establish biological identification.
The final production export used built-in checks with sampled cutouts, not an
exhaustive independent readback.

Future paper-analysis outputs belong under the configured shared `analysis` root.
Resolve actual input/output locations from the local YAML and artifact records.
Licensing/upstream attribution, citation metadata, redistributable examples and
any repository ownership transfer remain separate publication work.

## Earlier evidence

[Complete status history through December 1](history/STATUS_THROUGH_2026-12-01.md)
preserves the earlier experiment details, validation limits and accepted outputs.
Absolute machine paths there are represented by `<repository>`, `<paper-root>`,
`<shared-root>` and `<analysis-root>`. Existing baseline and accepted-artifact hash
manifests remain unchanged.
