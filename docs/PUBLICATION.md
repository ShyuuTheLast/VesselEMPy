# Public source and release preparation

Canonical repository: https://github.com/ShyuuTheLast/VesselEMPy.
The Python package and command are `VesselEMPy`; see [migration](MIGRATION.md).

The earlier owner-approved transition preserved public commit
`fbaa80e1437aaeb6b5e30d99a5ef13f6aad5c9b9` as `legacy-before-v0.2.0` and updated
`main` from public history. The December 3 cleanup continues that history on the
existing remote. It does not import the earlier private workstation Git history,
transfer ownership, publish research datasets or create a release tag.

## Source layout

Installed functionality belongs in `src/VesselEMPy`. Historical research drivers
remain in `scripts/`, with their scope and dependencies in the
[script inventory](RESEARCH_SCRIPTS.md). The source distribution includes public
configs, scripts, documentation, tests, original figures and dependency records.
The wheel contains the installed package and CLI.

Machine overrides are ignored `configs/*.local.yaml`; the root switchboard selects
`configs/default.local.yaml`. Research roots use a separate local YAML. Data, runs,
outputs, local environments and these overrides are excluded from Git and build
artifacts. The documented examples require user-provided data.

Before synchronizing source, run the tests, check dependencies and diff whitespace,
inspect package contents, and test the built CLI outside the checkout. Preserve
original inputs and accepted results; packaging tests use synthetic data.

## Before a versioned toolbox-paper release

- Resolve a project license and upstream attribution. Do not invent an author or
  license decision from repository visibility.
- Add citation metadata after authorship, title and archival identifiers are final.
- Supply a redistributable small example and its expected outputs under clear terms.
- Archive evaluation datasets/results separately with provenance and distribution
  permissions. Hash manifests verify files but do not back them up.
- Treat the full dated morphology recipe as experimental until its configurable
  input contract and transfer behavior are established. It is not a universal
  artery/vein classifier.

Historical source snapshots and original figures remain available through public
Git history and the recorded manifests. No new scientific result is implied by
source synchronization.
