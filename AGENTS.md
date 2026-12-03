# Project instructions

The public repository, Python package and terminal command are **VesselEMPy**.
The existing checkout and environment may retain the historical Vessel2Graph name.
Source lives in `src/VesselEMPy`; use `python -m VesselEMPy` or `VesselEMPy`.
See `docs/MIGRATION.md` for old installations.

Read `docs/STATUS.md` and `docs/PROJECT_CONTEXT.md` before substantive changes.
Read `docs/PHASE2_PARAMETER_ESTIMATION.md` before estimator changes and
`docs/CLUSTER_HANDOFF.md` before production/environment changes. Update STATUS
with substantive work and its actual validation scope. Full earlier session notes
are preserved in `docs/history/STATUS_THROUGH_2026-12-01.md`.

## Working boundaries

- Do not spawn subagents unless explicitly requested or required by applicable instructions.
- Preserve accepted inputs, skeletons, classifications, volumes and manuscript revisions.
  Code packaging does not authorize rerunning or retuning the scientific workflow.
- The frozen mouse visualization example is `lower_cleanup_final_2026-11-08/`
  under the configured research analysis root. The user accepted it on November 9
  and explicitly skipped junction merging. Do not resume merging or classification
  tuning without a new request. Earlier upper10/context exports remain comparisons.
- The final raw class counts for IDs 1/2/3/4/6 are 11724/90/54/689/480. Manuscript
  displays pool 6 into 1. Do not silently rewrite the raw production artifacts.
- Geometric classes are candidate groups, not established artery/vein identities,
  blood-flow direction or universally validated anatomy. Reference annotations
  informed development; they are not a blind validation cohort.
- The latest manuscript is `manuscript_revision_2026-12-01/` under the analysis
  root, file `VesselEMPy_manuscript_2026-12-01_fig4_benchmark_param_rationale.docx`
  and its PDF. The coordinate source/drain prototype is not a packaged CLI.
- All new paper-analysis outputs belong under the configured `analysis` root.
  In this checkout its original shared-cluster location is preserved in ignored
  `configs/research.local.yaml`. Read that file for actual paths; never infer input
  locations from an output root or move existing artifacts implicitly.
- Root `config.yaml` selects ignored `configs/default.local.yaml`. Public users
  copy `configs/example.yaml`; historical research scripts have separate roots
  documented in `docs/RESEARCH_SCRIPTS.md`.
- Keep datasets, outputs, environments, secrets and machine-specific overrides out
  of Git/distributions. Preserve public Git history. Commit/push only when requested;
  the December 3 user request authorizes cleanup and synchronization to the existing
  `ShyuuTheLast/VesselEMPy` remote. No repository transfer or release was requested.

## Scientific invariants

- Confirmed initial macaque spacing is ZYX `(320, 256, 256)` nm and mouse spacing
  is `(1280, 256, 256)` nm. Do not infer spacing from filenames. Macaque selects
  label 1; label 2 is an unrelated object. Other experiments record their own spacing.
- Binary-only TEASAR estimates must come from the input mask, never from accepted
  reference skeletons or reference-fitted coefficients. Reference-calibrated v1
  remains historical. See `src/VesselEMPy/volume_estimation.py` and
  `docs/PHASE2_BINARY_ONLY.md`.
- Preparation must be explicit. Do not automatically connect separate components
  or introduce topology-changing cleanup or full-volume parameter sweeps as defaults.
  Closing/filling experiments preserve originals and record voxel/component changes.
- Preserve phase-1/phase-2 references and `docs/PHASE2_ACCEPTED_MANIFEST.json`.
  Frozen saved artifacts are references, not proof of generalization.
- Stud pruning is opt-in and changes skeleton branch identity; rebuild downstream
  ownership/measurements before reusing class tables after topology changes.

## Environment and checks

Production computation belongs on Yale Misha with suitable CPU/RAM allocations.
Keep environments/caches local to the workspace; do not change global PATH, shell
profiles or system Python. The user prefers Miniconda. `scripts/activate.sh` can
reuse `.tools/conda-envs/vessel2graph`; new environments default to VesselEMPy.
Windows activation remains in `scripts/activate.ps1`.

Keep Kimimaro 4.1.2 with cloud-volume 10.4.0 and the core constraints unless changing
dependencies deliberately. The earlier newer cloud-volume combination broke the
synthetic test. Use `requirements-core.txt` and existing platform lockfiles.

Run appropriate tests using the workspace interpreter, then `git diff --check`.
For distribution changes, build and inspect wheel/sdist contents and verify the
installed CLI outside the checkout. Avoid running real volumes for packaging tests.
Do not describe sampled checks as exhaustive or cached export timing as a fresh
end-to-end benchmark.
