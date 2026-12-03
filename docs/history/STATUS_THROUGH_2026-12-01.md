# Status — 2026-09-09

## Parameter rationale wording reviewed — 2026-12-01

Current manuscript is shared `paper_analysis/manuscript_revision_2026-12-01/`
`VesselEMPy_manuscript_2026-12-01_fig4_benchmark_param_rationale.docx` and PDF.
Another agent added the justification; user approved four review corrections.
Five text occurrences changed (including the TableS1 repeat): resolution-scaled
length wording, scope of sensitivity assessment, relative influence of component
weights, and alternative radius weights for the final rule. No other paragraphs
or DOCX parts changed. Backup/audit and PDF review pages in analysis/wording_review.
This supersedes the figure/benchmark-only copy as the current manuscript.

## December 1 manuscript: Figure 4B and matched export benchmark — 2026-12-01

Updated copy: shared `paper_analysis/manuscript_revision_2026-12-01/`
`VesselEMPy_manuscript_2026-12-01_fig4_benchmark.docx`, with rendered PDF,
standalone PNG/PDF/TIFF figure and evidence/response records. Source is the
user-supplied December1 no-source/drain manuscript; it remains unchanged.
Figure4B selects the frozen689 penetrating branches in purple against gray
context. Cached meshes/camera reused; A/C/D pixels and geometry/labels preserved.

Recovered the November8 matched cached-export comparison: original serial
median16.44s versus8-worker5.20s (3.16x); largest sampled summed RSS0.693 versus
1.996GiB. Two runs/configuration, warm caches, two historical upper-context
tables on294,203,910 crop-grid voxels; every HDF5/precomputed voxel exact in
all10runs. Added TableS4 and scoped methods/results/discussion; no rerun or
full-pipeline speedup claim. Comments27/33 resolved; all44 bodies preserved.

User subsequently assigned parameter justification to another agent. This
deliverable leaves the complete parameter section and comments20/22 unchanged.
Preliminary combined draft is archived under analysis/superseded_parameter_draft.
Continuity issue explicitly skipped. Repository ownership, Neuroglancer links,
and author declarations remain open. No scientific recomputation, commit/push,
repository transfer or publication. See output README and document/layout audits.

## Manuscript v4: four displayed groups, researched palette and compute supplement — 2026-11-09

New review output: shared `paper_analysis/manuscript_revision_2026-11-09_v4/`.
User requested Figure3 colors revert, researched distinct morphology colors,
removal of transition class from visualizations/text, and supplementary recorded
compute measurements. Fig3 PNG/PDF/TIFF exactly match v2's then-Fig2; Fig1 remains
v3 unchanged. Morphology now uses PaulTol muted subset: upper#117733green,
lower#DDCC77sand, penetrating#AA4499purple; capillary gray. Research sources are
saved inanalysis/palette_sources.txt. Red/blue remain the source/drain encoding.

Display map6→1 applies to Fig2, Fig4A/B and S1. B was rerendered from cached gradient
with only2/3/4colored; distances unchanged. The removed class is absent from
manuscript text/captions/tables. Pooled branch metrics/voxel counts are exact:
capillary-like12,204branches,883.3659mm,medianradius1.810193µm,
158,328,519voxels/69.30294%; upper/lower/penetrating unchanged. Total13,037branches,
228,458,601selectedvoxels. Original classification/geometry/full volumes preserved;
no new full volume exported. The paper's residual assignment now goes directly to
capillary-like after connector promotion. Source provenance records the mapping.

SupplementTablesS2/S3 report11.459Ggridvoxels,228.459Mselected,1.316864×0.913920×
0.798720mmXYZ,logical/stored sizes,IntelXeonGold6458Q nodes, CPU/RAMbudgets and
observed memory/time scopes. Historicalsacct placement corroborated by node
inventory; currentlscpu notsoleevidence. Skeleton3424.82s includes preparation317.71,
thinning1417.61,EDT30.82,graph/cleanup1597.46. Skeletonjob8CPUs/316GiB,
119.27GiBSlurmMaxRSS; LCC125.73GiB. Cleanedownership851.32s. Cachedexport56.57s,
8workers,2.84GiBsampledsummedprocessRSS,6.16meanCPU; wholecachedrule/exportupdate
61.13s. These are recorded stages/nested timings, not fresh end-to-end or a new
four-group benchmark. Seeanalysis/compute_supplement.json andcompute_provenance.

All12references retained andcited. Sixfigures embedded andseparatelysaved in18files.
OriginalArial11/Letter formatting retained; realPDF layoutreview included. No new
benchmark,whole-volumeprocessing,repositorysyncorpublication. Priorrevisionskept.


## Manuscript v3: separate morphology schematic, palettes, efficiency and visible S1 — 2026-11-09

User requested splitting Fig1, replacing class colors throughout, focusing mouse
scatter/share panels on upper components, adding implementation-efficiency methods,
and making supplementary skeleton/surfaces visible. New review output: shared
`paper_analysis/manuscript_revision_2026-11-09_v3/`; prior revisions preserved.

Fig1 retains originalA/C and now has branch identity only inB/D. NewFig2 is a
curved synthetic morphology/context workflow, explicitly conceptual. The macaque
branch example is nowFig3; mouse volume/source-drain isFig4. Shared class palette:
capgray,upperwine,lowerteal,penetratingroyalblue,transitiongold. BranchID examples
also use a consistent muted palette. Source/drain raster is unchanged and appears
only inFig4B. Fig4C shows upper size/Y;4D shows top10vs38 share ofΣLr90.7%/9.3%,
explicitly not volume. Caption identifies this as one multi-metric example.

S1 now has complete skeleton plus a second matched panel with actual cached
surfaces; all1,999,547edges represented. Noncap surfaces opacity0.40, cap0.14,
stronger unlit lines. S2 local historical assignments re-rendered with same pixel
counts in gray/wine. No classification, geometry, volume or distance changes.

New Methods subsection explains cKDTree foreground/slab/batch ownership and
threads, categorical branch-owner lookup reuse, spawned tile workers, bounded
queue, worker compression and one parent HDF5 writer. EDT remains for radii.
Cached ownership requires unchanged seeds/geometry/mask/branch decomposition and
cannot encode arbitrary within-branch continuous fields. Recorded56.57s and2.84GiB
sampled summed process-tree RSS are cached-export statistics, not fresh assignment.
Evidence in analysis/efficiency_implementation.{txt,json}; no new benchmark/tests.

Four main figures/two supplements saved separately asPNG/PDF/TIFF and embedded
in original-Arial/Letter DOCX. All12references retained and cited. Real PDF layout
copy and HTML included; reference/image audit underanalysis. Junction-search future
direction retained. Repo cleanup/sync remains next-session work; nothing published.


## Manuscript formatting and figure-style revision v2 — 2026-11-09

User requested four presentation/content fixes before reviewing the rest. New
output: shared `paper_analysis/manuscript_revision_2026-11-09_v2/`; preserve the
original commented draft and first revision. Restored original embedded Arial
fonts,11pt body, Letter pages,1-inch margins, heading and caption styles. Removed
colored header and forced figure page breaks. Figure1/2 placed at6.0in width;
other figures6.5in. Compact Figure2/3 composition retains the same scientific data.

Figure1A/C use the exact original raster; B/D are redrawn in the original curved
network/node/vessel style for branch identity, morphology/context and source/drain.
Figure3A/B retain identical cached volume renders; C retains its data. D now shows
48 original upper components: top10retain90.7% of summed length×median-radius
score, with a narrower upper Y layer. Position uses edge-length×branch-radius
weighted global-Y centroids. Explicit top10 ranking is stated; no automatic
position threshold or volume measurement is implied.

Original Finding similar vascular junctions future direction restored, including
Li et al. Graph Matching Networks as reference12. All12references are cited,
including every previously used paper suggested by Javier. Reusability now refers
directly to saved artifacts, without temporary release-packaging commentary.
Repo cleanup/sync remains a separate next-session task; no sync or publish done.

Separate PNG/PDF/TIFF figures, DOCX, HTML, PDF layout copy, source, revision notes
and artifact index are in the v2 folder. A local isolated LibreOffice conversion
was installed under/tmp for actual document rendering; original embedded fonts
are retained and rendered as Arial. Final PDF has14pages with no blank pages or
large forced gaps. All5embedded images match separate PNGs.
No classification, geometry, volume or graph-distance recomputation was performed.


## Manuscript revised with separate figures and coordinate source/drain overlay — 2026-11-09

User authorized the proposed manuscript restructuring and requested separate figures
also embedded in the DOCX. User additionally emphasized that every discussed paper
must appear in the references. Completed shared output:
`paper_analysis/manuscript_revision_2026-11-09/`.

New editable DOCX and matching HTML reading copy; three main figures plus two
supplementary figures, individually saved as PNG/PDF/TIFF and embedded in the DOCX.
Fig1 now explains branch instances and morphology/context grouping. Fig2 reuses
macaque_176nm_p2 volumetric panels and adds matching branch-adjacency insets.
Fig3A is the frozen final classification; Fig3B shows upper-source red and
lower-drain blue above/below, gray capillaries, and continuous geodesic color.
Fig3C/D show penetrating thickness and lower size/position decisions. Old standalone
hop figure removed; historical mixed-junction illustration is explicitly scoped as S2.

One-off coordinate prototype accepts optional source/drain CSVs in global XYZ nm,
snaps to skeleton with saved distances, and computes physical shortest paths on the
FULL graph. The demonstration uses14998 upper and5332 lower anchor nodes; all
1996355 nodes reach both sets. t=d_source/(d_source+d_drain), sampled on render
surfaces. Coordinates are supplied anatomical roles, not inferred identities/flow.
No new full gradient volume or packaged source/drain command was claimed. Release
packaging is deferred at user request. Classification and geometry unchanged;
no junction merging. Render-only ZYX subsampling2x4x4; counts remain full resolution.

References include VesselExpress, Ji, Sargent, and How preprint v1, plus actual
dataset/software references:11 entries, all cited and no unresolved citation IDs.
Methods/results/captions updated; radius IQR and end-asymmetry denominators match
actual branch MEAN radius. All5 DOCX embedded PNGs exactly match separate figure
files. Figures visually inspected; no Word/LibreOffice pagination render available.
No separate pipeline tests/exhaustive volume readback were repeated. revision_notes.txt
records all11 expert comment responses and remaining author/funding/declaration and
public-release/archive details. Original commented draft is preserved.

## Final classification visually accepted; manuscript revision resumed — 2026-11-09

User visually accepts shared `paper_analysis/lower_cleanup_final_2026-11-08/`
as good enough for the manuscript and explicitly skips junction merging. Freeze
this classification/skeleton/volume as the current visualization example. Do not
start further cleanup, classifier tuning, or junction contraction without a new
request. This acceptance does not change the recorded limited check scope of the
final export. The user now asks what remains for manuscript revision.

The annotated draft remains
`<paper-root>/VesselEMPy_draft_2026-10-21_JJH.docx`.
It still describes the older 14,668-branch mouse example and lists custom node
attribute projection as future work. Current categorical branch-table import and
parallel export are implemented. Revise the scientific narrative, methods,
figures/results/provenance, and Javier's eleven comments against this final state.
Describe the classification as data-adaptive geometric grouping with explicit
spatial/connectivity rules; document the upper top10 choice and crop-axis context.
How's annotations are an expert reference used during development, not a blind
validation cohort or input labels to the geometric classifier. No new annotation
accuracy claim has been established for the final postprocessed volume.

## Lower-thick cleanup skeleton and full volume produced — 2026-11-08

User accepted the lower-component proposal and requested the new skeleton, full
volume, and updated rules as the final classification tune before junction merging.
Output: shared `paper_analysis/lower_cleanup_final_2026-11-08/`. The previous
`cc_morphology_context_2026-11-08/` remains preserved for comparison. This new
output awaits visual review; no junction merging or geometry change was applied.

Applied the accepted log-k2 size boundary100.585840um^2 on sum(length * branch
median EDT radius):18 lower dust CCs/18 branches enter the residual pool. Among
survivors, size-weighted Y k2 boundary940.824324um keeps10 bottom CCs/54 branches
as lower thick;26 nonbottom CCs/79 branches enter the penetrating candidate pool.
Rebuilt that pool before fitting thickness:1795 branches/647 CCs; log-radius k2
boundary3.544376359um retains73 CCs/683 branches.
Six individual upper--penetrating connectors give689 final penetrating branches.
Lower is an additional direct transition anchor, not a connector or penetrating
selection criterion. Original capillary labels and upper10/90 branches remain fixed.

Final branch counts1/2/3/4/6:11724/90/54/689/480; class5 empty;259 branch labels
changed relative to the accepted prior volume. Of79 lower candidates,78 remain
penetrating. Former lower branches finish as5 capillary,54 lower,78 penetrating,
and14 transition;38 final transitions receive support only from lower thick.
Exported voxel counts1/2/3/4/6:148612509/26122038/7658822/36349222/9716010.

Driver `scripts/project_lower_cleanup.py`; optional `lower_transition_anchors`
flag in `morphology_context_labels`, false by default to preserve the previous
rule. New graph node attribute `lower_cleanup_class`. Output includes standalone
class skeletons, graph/branch labels, full HDF5 and precomputed segmentation with
matching skeletons, per-component outcomes, source snapshot, and `rules.md`.

Skeleton production 4.51s; full volume export
56.57s with8 workers (writing phase
45.92s); total production 61.13s.
Existing voxel-to-branch ownership reused. At the user's explicit request,
separate tests, independent skeleton readback, exhaustive full-volume readback,
and a full hash sweep were skipped. Built-in source provenance, mask coverage,
counts, and 60 sampled HDF5/precomputed
cutouts remained active. Do not describe this as exhaustively verified.

## Lower-thick dust and position investigation completed; baseline preserved — 2026-11-08

User visually accepts the CC morphology/connector skeleton and volume ("Looks
perfect"), then requests investigation of lower-thick cleanup before returning
to junction merging. Working baseline is shared
`paper_analysis/cc_morphology_context_2026-11-08/`. Proposed ordering: lower dust
to residual; substantial nonbottom lower CCs to penetrating candidates BEFORE
CC reconstruction/thickness fitting; surviving lower thick adds transition
anchors. Existing upper--penetrating connector exception remains separate.
No junction merging has been applied; prior work only probed candidate centroids
and recalculated radii. Lower production labels remain unchanged in this turn.

Saved `paper_analysis/lower_cleanup_investigation_2026-11-08/`: size fits, nine
size/position proposals, per-CC and per-branch diagnostic roles, inspection
coordinates, leave-one-CC-out sensitivity, two PNG/PDF figures, report and hashes.
Only cached tables and the small lower-only skeleton were read; no dense volume.

All 54 lower CCs / 151 branches analyzed. Raw-size k2 isolates only CC1; log-size
k2 yields boundary **100.58584 um^2** on sum(length * branch median radius), with
**18 small CCs (IDs37–54), all single branches**, versus36 larger CCs. Small CCs
are0.512–23.729um long, account for2.1044% of lower size score,2.6870% of length,
and3.7256% of cached assigned volume. This is a candidate dust split, not proof
of artifacts or a uniquely empty gap. Log-size k3 finds tiny/medium/dominant
groups15/34/5 with boundaries71.305 and893.919um^2. Keeping only dominant5 would
reject49CCs and22.46% of assigned lower volume, including100–140um components.

For log-k2 size survivors, Y k2 weighted by CC size has centers **796.738 and
1084.911um**, boundary **940.824um**. Length weighting gives **937.902um** and
identical bottom membership. Equal-CC weighting gives875.990um and additionally
calls CCs10,19,22,28,36 bottom. Primary proposed roles (not applied):
- Bottom thick: **10CCs /54branches**, IDs **1,3,4,6,13,14,18,20,34,35**;
  Ycentroids977.708–1104.786um;70.49% of cached lower volume.
- Enter penetrating candidate pool: **26CCs /79branches**, including middle
  CCs2/5;25.78% of cached lower volume. Penetrating CCs/classifier NOT rerun yet.
- Enter residual pool as dust candidates: **18CCs /18branches**,3.73% of volume.
  Later context rules would decide transition/capillary; geometry is not deleted.

Leave-one-CC-out refits, evaluated on all54 original CCs, produce size boundaries
80.50–144.43um^2 and Yboundaries916.27–943.98um. Dominant CCs1–5 keep their roles
in every refit. Variable IDs10,28,31–39; CC10 is the main positional boundary
case (centroid934.8um, full Yrange920.6–949.0um). CC39 is a17.2um fragment near
Y1056.1um; log-k2 removes it but log-k3 tiny-group removal retains it. Coordinates
and decision frequencies saved for inspection. These are perturbation diagnostics,
not confidence intervals or biological validation.

Validated all151 branches exactly match class3 in the accepted current table.
Reconstructed sizes from branch lengths/radii; lower cached voxels10,865,169.
Small skeleton reproduces centroids within5.35e-12um and lengths within1.37e-12um.
All inputs unchanged. No accepted label edits, full classifier refit, new skeleton
or volume export, or topology/radius change. Script
`scripts/investigate_lower_cleanup.py`; main analysis/report3.08s.

## CC morphology selection, connector skeleton and full volume completed — 2026-11-08

User selects the prior thicker category-4 CC group to replace direct upper-contact
selection, with individual upper--penetrating connector branches promoted, then
one-branch transitions and residual capillary demotion. Also explicitly requested
the full volume projection after the skeleton. Output:
shared `paper_analysis/cc_morphology_context_2026-11-08/`.

New `morphology_context_labels` in `src/VesselEMPy/context_postprocessing.py`
accepts complete original upper/penetrating CC selections. It preserves original
capillary and lower labels. Original class5, rejected upper and rejected
penetrating enter a residual pool. A residual branch qualifies as connector only
when retained upper and morphology-selected penetrating contact opposite distinct
endpoints. Same-junction side branches do not qualify. Connector pass simultaneous,
not recursive, and promotes individual branches only. Remaining residual branches
directly touching upper or final penetrating become transition; all others become
capillary. Transition does not propagate; lower does not anchor anything.

Selection is exactly the prior log-radius k2 thicker group:80 CCs/549 branches,
fitted boundary3.569224794um; no extra length/volume filter. Upper10 still90branches;
lower151branches. Six original-class5 connectors promoted: **2119,5209,6378,9403,
10558,11385**. Three same-junction-only side branches not promoted. No original
capillary branch qualifies as an opposite-end connector in this dataset anyway.

Final class1/2/3/4/6 branch counts **11881/90/151/555/360**, class5 empty.
Recovered360 previous-upper10 capillary branches to penetrating;6 old transitions
also promoted. Of old285penetrating,189 remainpenetrating,85becomecapillary,
11transition. Total701branches differ from upper10. Originalcapillary9162 fixed.
Verified voxel counts1/2/3/4/6: **151247608/26122038/10865169/32827621/7396165**.

Nineteen focused rule/export tests passed. Skeleton attributes read back exactly;
all1,999,547edges preserved; independent endpoint/branch-graph check reproduces
rules; sourcehashes unchanged. Classification saved under `classification/`,
including graph, branchreasonCSV, connectorsCSV/JSON, stagearrays, selections,
classlegend and precomputedskeletons. Three-way skeleton comparison inspected.
Skeleton computation/export verification5.52s. Driver:
`scripts/project_cc_morphology_context.py`.

Eight-worker full HDF5/precomputed projection completed using existing verified
branch ownership: **59.48 s** full export, **47.84 s** writing kernel across1540tiles,
average5.43CPU, peak summedprocessRSS2.54GiB. Separate exhaustive readback took
**328.88 s**, average1.04CPU, peakRSS12.98GiB. Recorded skeleton/export/validation
stages total **393.88 s (6 min34 s)**, of which generation is65.00s; additional plot,
report and manifest overhead is small. Nineteen focused tests took29.48s separately.

Every HDF5 and precomputed voxel equals the new branch-class lookup, including
all11,459,185,920gridvoxels and228,458,601vesselvoxels. Cached branch counts and
predicted class counts match exactly. Projected graph geometry and attributes
match; all class skeleton files are byte-identical to the validated preview.
Input hashes unchanged; root `status.json` is complete. Full reports and artifacts
at `README.md/html`, `volume_validation.json`, resourcesJSON, snapshots and hashes.
Viewer volume at `volume/precomputed/`, matched skeletons beneath `skeletons/`;
standalone skeletons at `classification/precomputed_skeletons/`. Previous exports
untouched. Existing8CPU/64GiB allocation used; no ownership/EDT recomputation.

User asked why59s is so fast: source branch assignment (~851s previously) is
reused, not repeated; class lookup/export is now parallel. Only1.994% of this
11.46billionvoxel grid is foreground. Source branch HDF5 is97.29MiB and new
class HDF5 is264.06MiB with their different chunk/compression settings. Full
verification is a separate, slower serial pass, not part of the59s export.

## Original category-4 CC morphology audited after over-removal concern — 2026-11-08

User reports that upper10's direct upper-contact requirement removes plausible
penetrating vessels one branch away from an upper trunk or disconnected by the
mask. Revisited the ORIGINAL cleaned, orientation-based category 4 before that
postprocessing. Upper10 remains a preserved comparison; its penetrating cleanup
is now under reassessment. No new classification or volume was applied.

Results at shared `paper_analysis/original_category4_components_2026-11-08/`:
**1716 branches / 676 CCs**, including **390 single-branch CCs**. Total length
71.183 mm, cached assigned volume 4,046,076 um^3. Primary size proxy is sum of
branch length times branch median EDT radius (um^2); cached voxel-count JSON
supplies assigned volume without any dense volume reads. Spearman size–volume
rho **0.9856**. Twelve CCs have zero assigned voxels but remain in skeleton stats.

All-CC medians (p10–p90): length **52.37 (6.93–241.89) um**, branches **1 (1–5)**,
length-weighted branch radius **2.577 (2.332–3.833) um**, size **140.57
(18.50–746.11) um^2**, assigned volume **1274.94 (111.48–9622.32) um^3**.
Maximum length1390.70 um, branches36, mean radius16.085 um. Also saved node
arc-weighted mean/median/p10/p90, spatial extents, inspection coordinates and
per-branch membership. CC IDs match the previous penetrating-component IDs,
not a size ranking; separate size_rank is supplied.

There is a dominant thinner population with a thick tail, rather than two clean
natural modes. Equal-CC KDEs in raw/log radius each have one prominent peak at
0.75/1/1.25 Scott bandwidth, including single/multiple-branch log-radius subsets.
Length-weighted log density has a secondary peak only at narrowest bandwidth.
Diagnostic KMeans k2 on raw radius splits at **5.091 um**, choosing26 thickerCCs;
on log radius splits at **3.569 um**, choosing80. These are exploratory partitions,
not replacement vessel classes; KMeans/silhouette alone do not establish bimodality.

Log-radius groups: thinner **596 CC /1167 branches**, thicker **80 CC /549 branches**.
Median radii **2.557 vs4.300 um**, median CC lengths **50.21 vs162.69 um**, median
branches **1 vs3**, median size **126.8 vs745.7 um^2**, median assigned volumes
**1100 vs14717 um^3**. The thicker group holds **66.8% of assigned volume** and
32.6% of length. Node mean/median log splits select77/82 CCs with boundaries
3.563/3.509 um; thicker-membership Jaccard vs branch-summary split **0.915/0.906**.
Thus radius-summary sensitivity is small compared with raw-versus-log scaling.

Upper10 retained only **35/676 CCs,285/1716 branches**,20.7% of length and39.9%
of assigned volume. It demoted **55/80** log-radius thicker CCs, including360
branches,14.007 mm length,1,308,229 um^3 assigned volume; even raw-radius thicker
group lost11/26 CCs. These are removal counts, not established anatomical errors.
Largest demoted thick examples include CC520 (35branches,1390.7um,meanR4.387)
andCC409 (5branches,892.3um,meanR6.418). Coordinates in report/table.

139CCs have >10% of local arc length on each side of the diagnostic3.569um radius;
CC averages can hide thickness variation. Also11/80 thickerCCs have total length
below their mean diameter, so thickness alone selects some very short pieces.
No artifact or anatomical identity is inferred from that criterion alone.

Four PNG/PDF figures inspected; report/CSV/JSON/source snapshots and hashes saved.
Independent endpoint union matches saved branch-graph CCs;176533 selected edges
unique; distinctCCs share no selected node. Length/size reproduction errors below
3.87e-12um/1.82e-12um^2; cached voxel sum48,232,981. All sources unchanged.
No graph/mask edits, EDT recalculation, anatomical labels, or dense volume reads.
Main analysis/report5.01s; cached supplementary summaries/report0.17s. Script:
`scripts/analyze_penetrating_components.py`.

## Lower-CC length-times-radius size versus position measured — 2026-11-08

User asks to test a skeleton-only size estimate, summing branch length times
branch radius instead of loading a volume. Completed at shared
`paper_analysis/lower_Lr_position_2026-11-08/` using only three small CSVs.
Independently resummed arc length times median node EDT radius for all 151 lower
branches / 54 CCs. Scores exactly match the earlier upper/lower CC ranking
definition; units um^2, a size proxy rather than a physical volume estimate.
Uses the preceding verified arc-length centerline centroids without radius
weights. Every CC receives equal statistical weight; upper10 remains unchanged.

All54 size vs X/Y/Z: Pearson **-0.081 / +0.345 / +0.004**; Spearman
**+0.107 / +0.197 / -0.111**. Log10(size) vs Y r **+0.288**. Removing largest CC1
reduces raw Y r to **+0.224**. Largest10: Y r **+0.531**, rho **+0.588**;
longest10: r **+0.574**, rho **+0.818**. Selected-subset results are descriptive,
not independent confirmation. All leave-one-out XYZ correlations saved.

CC1–5 scores **11392.6 / 3877.9 / 3479.6 / 1750.9 / 1458.1 um^2**, at centerline
Y **1104.8 / 810.5 / 1081.8 / 1067.9 / 816.9 um**. Middle CC2 exceeds bottom
CC3/4; no one-sided size threshold can retain bottom CC4 while rejecting middle
CC2. Size is useful for removing small fragments, but substantial middle/lower
components still need position and/or connectivity to distinguish them.

Saved table, raw/log Y plots (PNG/PDF), summary, README.md/html, source snapshot
and hashes. Score reconstruction error exactly zero; max length error 1.37e-12 um.
All branch IDs unique and exactly match accepted lower class; inputs unchanged.
No dense volume/graph/node arrays loaded, no labels or geometry changed.
Analysis/report runtime 5.12 seconds; plot inspected. Script:
`scripts/analyze_lower_size_position.py`.

## Lower-CC average node radius versus position measured — 2026-11-08

User asks whether average node radius within a CC correlates with position.
Completed read-only analysis of all 54 unchanged lower-category CCs at shared
`paper_analysis/lower_radius_position_2026-11-08/`. Uses cached node EDT radii;
no dense volume read, radius re-estimation, labels or geometry changed.

Ordinary means count each unique node once. Physical-length means weight each
node by half the length of incident selected CC edges. XYZ centroids use the same
node/length weights without any radius weighting (unlike the older Lr-weighted
centroids). One equal vote per CC for primary Pearson/Spearman statistics.

All54, arc-weighted mean radius vs X/Y/Z: Pearson **-0.228 / +0.029 / +0.028**;
Spearman **-0.087 / -0.134 / +0.037**. Ordinary-node Y r **+0.005**, rho **-0.181**.
Thus no strong overall Y trend across every lower fragment. Largest ten by the
existing Lr score: Y r **+0.536**, rho **+0.515**. Ten longest (selection does not
use radius): Y r **+0.565**, rho **+0.648**. Length-weighting the 54 CCs themselves
gives Y weighted r **+0.519**, a distinct statistic emphasizing longer structures.
Excluding thick bottom CC3: all remaining53 have equal-CC Y r **-0.200**, rho
**-0.199**; leave-one-out statistics recorded. These are descriptive associations
within selected CCs from one network, not independent anatomical replication.

Mean node radii (arc weighted), CC1–5: **7.374 / 6.204 / 13.992 / 5.208 / 4.691 um**.
Bottom CC4 remains thinner than middle CC2; larger-component trends do not give
a clean thickness/position cutoff. Arithmetic means support the same conclusion.

Saved tables/JSON, XYZ scatter plots, all54-versus-largest10 Y comparison,
README.md/html, source snapshot and hashes. Unique-node counts and CC arc lengths
match existing records; node-radius means reproduce the previous audit within
2.76e-14 um; source hashes unchanged. Main analysis/report took 7.32 seconds.
Script `scripts/analyze_lower_radius_position.py`. Upper10 baseline preserved.

## Upper10 visually accepted; lower-anchor review saved — 2026-11-08

User: "Upper 10 looks awesome. The only thing remaining really is the lower thick
ones." Treat upper10 as the accepted visual baseline. Its 151 lower branches / 54
CCs were deliberately left unchanged; no new lower selection has been accepted.

Read-only review saved under the shared `paper_analysis/lower_anchor_review_2026-11-08/`:
all 54 lower CCs joined to saved upper10 full-graph depth, size, thickness,
position and current neighboring classes; provisional support counts for lower
sets [1], [3], [4], [1,3], [1,3,4]. No dense mask read or label changes.

Main bottom candidates 1/3/4 have Y centers 1107.8/1083.7/1068.5 um,
length-weighted radii 7.57/13.85/5.30 um, upper10 hop medians 17/19/27.
Middle CCs 2/5 have Y 809.7/815.9 um, radii 6.29/5.02 um and hops 12/13.
Size or radius alone does not separate these groups. CC4 needs an independent
seed; requiring noncapillary reachability from CC1 would exclude it.

Connector 8497 between CC1/3 is 2.928 um long and radius 8.606 um. Originally
penetrating, it is now capillary-like under upper10 (unsupported original P CC).
No contextual connector relabeling was applied. In a support-only probe, lower
CCs 1/3/4 (42 branches) touch 13 original penetrating CCs / 50 branches, all now
gray in upper10. These counts are exploratory support footprints, not a chosen
lower filter or revised classification. A lower-side extension should reuse
original candidates, preserving ORIGINAL capillary labels while allowing
upper-only demotions to receive lower support. Current lower fragments and all
accepted volumes remain unchanged. Source hashes and adjacency lists verified.

## Degree-based classification method document written — 2026-11-08

At the user's request, saved a standalone Markdown method description:
`<analysis-root>/degree_based_classification.md`.
It distinguishes node degree, shortest branch-hop depth, and the implemented
upper-anchored CC/contact rules; documents filtering order, the exact residual
pool, one-branch transitions, fixed original capillary/lower labels, both anchor
selections, example chains, branch counts, node/volume projection, validation,
limitations and links to outputs/code. Explicitly records that global hop-depth
thresholding and a lower-side filter have not been applied. This is documentation
only; no classifications, skeletons or volumes changed.

## Both full upper-context classification volumes completed — 2026-11-08

Completed and exhaustively verified at the requested shared-storage root:
`<analysis-root>/upper_context_volumes_2026-11-08/`.
`upper3/precomputed/` and `upper10/precomputed/` each contain a full segmentation,
segment names and matched class skeletons. Each variant also contains HDF5
`segmentation.h5` (`main`, ZYX), attributed graph, class CSV, legend and provenance.
README.md/html includes matched volume slices and the controlled worker benchmark.
The adjacent `.production.log`, source snapshots and artifact hashes are saved.

Both requested upper filters are preserved. The upper CC filter precedes all
connectivity decisions; class 6 is transition, class 5 is absent at the end.
Original capillary labels and lower candidates stay fixed; lower is not an anchor.
No fitting, skeleton pruning, radius change, mask repair or nearest-seed rebuild.
Saved hash-verified branch ownership is reused exactly. All new artifacts are in
shared storage; complete original home-directory inputs were only read. Their
hashes remain unchanged. The copied shared-storage class-preview directory lacked
its tables/skeletons at startup, so it was not used as the classification source.

Export of BOTH variants: **88.75 s** including graph/skeleton exports and 60
precomputed readback cutouts per variant. Parallel writing kernel: **68.13 s**,
1540 tiles of 32x512x512 ZYX, 8 workers. Complete-export CPU average **5.73**,
peak sampled summed process-tree RSS **2.50 GiB**. Existing allocation 8 CPUs/64 GiB.
Separate exhaustive validation: **533.69 s**, average **1.04 CPUs**, peak sampled
RSS **12.83 GiB**. The full validation is serial and deliberately reported apart
from the parallel export; its time must not be included in an export-only speedup.

Every voxel of BOTH HDF5 and BOTH precomputed volumes equals the branch-class
lookup, including all background (11,459,185,920 grid voxels per volume).
Both retain exactly **228,458,601 vessel voxels** and match the earlier branch
counts. Both attributed graphs preserve every original array; node attributes
match the LUT. All exported class skeleton files are byte-identical to the
earlier independently verified previews and cover 1,999,547 source edges each.

Class voxel counts 1/2/3/4/6:
- upper3: 176366884 / 20071848 / 10865169 / 16220884 / 4933816.
- upper10: 167647591 / 26122038 / 10865169 / 19230392 / 4593411.

The prior 13 focused tests remain applicable; projection code was unchanged
since those tests and the 10 exact real-crop benchmarks. Production now supplies
the previously missing full-volume verification. Matched slice/performance plots
were visually inspected. Driver `scripts/project_upper_context_volumes.py`;
report `scripts/report_upper_context_volumes.py`. No commit/push or hosting.

## Both upper-context volumes resumed in shared analysis storage — 2026-11-08

The user explicitly resumes production of the newly classified volumes. Continue
both upper3 and upper10 variants with the measured 8-worker exporter. New output:
`<analysis-root>/upper_context_volumes_2026-11-08/`.
The saved branch volume's original and shared-storage copies have identical
hashes. The copied upper-context preview folder in shared storage is incomplete
(class tables and class skeletons absent), so the driver uses complete original
home-directory inputs and records their hashes. This does not recreate outputs
under home. No source relocation, classification change, or nearest-seed rebuild.
Existing allocation remains 8 CPUs / 64 GiB. The driver will validate every voxel
of both output formats, preserve source hashes, and snapshot implementation.

## Future paper-analysis output root changed — 2026-11-08

User directs future outputs to:
`<analysis-root>/`.
The directory already exists. Save new experiment directories, classified
volumes, benchmark artifacts, figures and logs there. This overrides the earlier
home-directory output paths for future runs, including any resumed upper-context
volume export. Input provenance must still be verified at its actual location.
Recorded the preference in AGENTS.md. No artifacts were moved and no computation
was resumed; the user's pause remains in effect.

## Incomplete classification volumes removed at user request — 2026-11-08

User explicitly requested deleting the incomplete full volumes, after first
printing the parent directory of older completed exports. Removed only
`<paper-root>/analysis/upper_context_volumes_2026-11-08/`
after verifying its failed status. Its adjacent log is preserved. Completed
`cleaned_classification_volume_2026-11-08/volume/`, older accepted exports, and
`class_projection_benchmark_2026-11-08/` remain. The experiment stays paused;
no volume computation or additional quota cleanup was started. The failed
output directory no longer exists and can be recreated on a user-requested resume.

## Class projection optimization benchmark complete; full export paused — 2026-11-08

User requested both upper3 and upper10 classified volumes plus measured parallel
optimization, then explicitly paused after the full run hit the home file-count
quota. **Do not restart exports or clean up quota until the user resumes.**
The user will handle quota. No task computation is still running.

New opt-in `src/VesselEMPy/class_projection.py` uses spawned processes with separate
read-only HDF5 handles, disjoint precomputed writes, gzip compression in workers,
and ONE parent HDF5 writer via direct chunks. Both tables share each input read,
mask validation and branch histogram. Bounded in-flight tasks are 32x512x512 ZYX
with existing output chunk sizes. Existing `project_classes` serial default stays
unchanged; `--projection-workers N` opts in. No skeleton/graph/ownership-stage
algorithm or cache fingerprint changed. Thirteen focused tests passed, including
parallel ragged-edge readback and existing classification rules.

Controlled benchmark:
`<paper-root>/analysis/class_projection_benchmark_2026-11-08/`
Three 97x1010x1001 crops preserve source/mask chunk layouts; both class tables are
exported. Two runs per configuration in forward/reverse worker order, warm caches.
Median seconds: original serial 16.4365; new one-worker shared pass 12.4631;
2 workers 7.2066; 4 workers 5.6040; 8 workers 5.2023 (3.16x vs original serial).
Every HDF5/precomputed benchmark voxel was checked exactly for both variants in
all ten runs. Measurements, phase timings, resource use and crop coordinates are
saved in results.json, per-run measurement.json and plan.json. CPU/RSS include
worker processes. Timed kernels omit graph/skeleton export and validation equally.

Full output attempt:
`<paper-root>/analysis/upper_context_volumes_2026-11-08/`
Driver `scripts/project_upper_context_volumes.py`, 8 workers within existing
8-CPU/64-GiB allocation 3491175. Uses hash-verified existing branch ownership;
no nearest-seed recomputation. Last logged progress: 494/1540 tiles at 30.55 s;
failed shortly afterward creating a precomputed chunk with errno 122.
**No complete new full-volume output exists.** Both variant directories contain
partial HDF5/precomputed files. Existing status files now explicitly record the
quota failure and user pause; logs/plan remain. Originals are unchanged.

Quota diagnosis: GPFS home has a 500,000-file hard limit; mmlsquota reported
499,981 files plus 19 in doubt. Storage was about 94/125 GiB, so this is file count,
not byte capacity. Benchmark output ~300 MiB and partial full run ~484 MiB.
No benchmark data or partial output was deleted or archived. Report-generation
script creation also failed due quota and is NOT present. A larger precomputed
chunk layout was considered but NOT implemented or benchmarked.

Resume: first confirm user has resolved quota. Preserve or explicitly identify
and remove only this failed run's generated partial output before retrying; the
driver requires a fresh destination. Run both variants with the already measured
layout, then exhaustive full-output validation, performance/report figures and
artifact snapshots/hashes. Benchmark reports remain JSON; manuscript/session
summary have not been updated for this paused work. No commit/push performed.

## Upper-only connectivity postprocessing previews completed — 2026-11-08

Tim specifies a new ordered rule and explicitly clarifies **upper CC filtering
comes first**. Original capillary-like branches are fixed. Retain whole original
penetrating CCs only if they directly share a junction with retained upper
anchors. Pool unsupported penetrating branches, rejected upper fragments and
original residual noncapillaries. Each pooled branch directly touching retained
upper/penetrating becomes **class 6 transition_candidate**; all others become
capillary-like. Transition is one branch only and never propagates. Final class
5 is empty. No topology, coordinates, radii, branch definitions or models change.

The previous upper census had not applied a definitive filter. Optional anchor
and lower-handling questions were asked; the user's additional steering confirms
filter-first ordering. In the absence of a selected cutoff, produced **both**
top-three and top-ten upper-CC previews. For this first upper-only pass all 151
lower candidates remain unchanged and are NOT anchors. These are explicit
preview assumptions, not a permanent filter choice or automatic universal rule.

Output:
`<paper-root>/analysis/upper_context_postprocess_2026-11-08/`.
The source has 676 penetrating CCs / 1716 penetrating branches.

| Upper CC filter | Upper branches | Kept penetrating CCs / branches | Transition branches | Newly capillary-like |
|---|---:|---:|---:|---:|
| Top 3 | 66 | 28 / 232 | 130 | 3296 |
| Top 10 | 90 | 35 / 285 | 170 | 3179 |

Final class-1/2/3/4/5/6 counts: top3 **12458/66/151/232/0/130**;
top10 **12341/90/151/285/0/170**. All 9162 original capillary labels stay fixed.
Unsupported original penetrating CCs ultimately become capillary-like under the
literal rule: direct contact with retained penetrating would join the same CC,
and direct upper contact would retain them. No unrequested bridging exception.
Transition labels require attachment to the supported structure, not a capillary
neighbor; 10/130 and 13/170 respectively lack a final capillary-like neighbor.
Those cases are audited rather than silently adding another classification rule.

The combined `classified_graph.npz` has `original_vessel_class`,
`upper3_context_class`, and `upper10_context_class`. Each variant has a full
branch class/reason table, explicit upper membership, penetrating CC decisions,
class legend and complete precomputed class skeletons. Original noncapillary
geometry is compared before/after in PNG/PDF; demotions show in gray. Per-class
skeletons include junction endpoints; sparse unowned junction attributes stay 0.

New opt-in `context_postprocessing.upper_context_labels` implements the rule;
driver `scripts/postprocess_upper_classes.py`. Nine focused rule/export tests
passed. Independent shared-endpoint reconstruction exactly reproduces all real
decisions. Both skeleton exports read back exactly and each partitions all
1,999,547 source edges once. Combined graph readback preserves all source arrays;
input hashes unchanged. Main run 11.51 seconds plus report finalization.

Cached branch-count aggregation projects 66,670,768 (29.18%) changed voxels for
top3 and 57,611,070 (25.22%) for top10. These are prospective counts only: **no
dense volume was read or regenerated**. Both class tables can reuse the accepted
branch ownership map later. Zero-voxel branches are absent from the sparse count
map and correctly contribute zero; an initial startup-only failure and log were
preserved separately. Original accepted classified volume remains unchanged.

## Farthest capillary-like branches: alternative-route audit — 2026-11-08

Tim asks whether the farther small branches have a shorter route to the upper
from another direction. The full-network BFS already minimizes over all routes.
Explicitly traced branches 1234/1349: both are **terminal twigs in the current
skeleton**, sharing junction node 165349 with branch 1348 as the third arm.
Their other endpoints each have graph degree one. Excluding the target edge
from a temporary endpoint graph leaves a 35-hop route to the shared junction
and no independent route to the free end. Entering either target gives 36 hops.

Both shortest paths pass through bottom CC 4; excluding that CC from the search
disconnects both targets from all confident upper seeds. Top-three versus top-ten
upper seeds both give 36 hops. All 48 current upper CCs give 35 through tiny
CC 41 (3.9 um long, Y 633.9 um), outside the main confident upper layer.
The free ends are 58.880 / 20.736 um inside the nearest first/last voxel plane;
this check does not establish why the other connections are absent. Do not
equate skeleton endpoints with demonstrated biological capillary endpoints or
claim cropping caused them. These terminal appendages should be distinguished
from substantial trunk candidates when interpreting the farthest-only test.

Audit, exact routes/endpoints, source hashes and report:
`<paper-root>/analysis/upper_seed_routes_2026-11-08/`.
No dense mask reads, graph edits, labels or previous outputs changed.

## Upper-seeded graph-depth hypothesis tested — 2026-11-08

Tim proposes that true lower trunks should be far from confident upper vessels
in graph degree, with farther branches disqualifying false lower candidates.
Completed read-only test in
`<paper-root>/analysis/upper_seed_depth_2026-11-08/`.
Degree is interpreted as shortest branch-adjacency hops. Primary seeds are all
66 branches of the top three frozen upper CCs; top-ten/90-branch seeds are a
sensitivity check. Full-graph paths are primary; current noncapillary-only
paths are a control. Capillary labels and all classes remain unchanged.

Full-graph lower CCs 1–5 have branch-length-weighted median depths **17 / 12 /
19 / 27 / 13 hops**. Bottom CCs 1/3/4 are farther than middle CCs 2/5. Their
median shortest physical path distances to branch arc midpoints are **1329.4 /
779.0 / 1281.1 / 2142.6 / 1013.9 um**, supporting the same bottom/middle
separation. All five hop medians are unchanged with the top-ten upper seeds.
Across all 54 lower CCs, seed-set rank correlation is 0.927; median absolute
change 0 hops, maximum 9 hops, so some smaller CCs remain seed-sensitive.

Across 54 CCs, median-hop Spearman correlations with Y / mean radius / S=sum(Lr)
are **0.632 / -0.149 / 0.214**. Physical path correlations are **0.861 / -0.172 /
0.224**. Depth is useful positional context, not a radius/size surrogate.
Bottom CC median depths occupy 89.6/95.8/99.7% CDF levels among existing thick
branches, versus 67.3/74.7% for middle CCs 2/5; these are descriptive ranks,
not chosen cutoffs or confidence probabilities.

The literal farthest-only rule rejects **all 54 lower CCs**: global max is
36 hops on capillary-like branches 1234/1349 (radii 1.81/2.20 um; Y 1064.7/
1076.4 um). All 54 also have farther continuations on nondecreasing-depth paths
(including equal-depth plateaus). Bottom trunks need not be graph termini.
Use relative depth alongside size/position rather than demanding no farther
branch. This is a proposed interpretation; no new classifier was fitted.

Noncapillary-only paths reach 2402/3875 branches and 46/54 lower CCs. Bottom CC 4
is among eight unreachable components; unreachable is not extreme-depth
evidence. That control reaches max 84 hops on a smaller middle penetrating
candidate and is more sensitive to seed expansion. Full paths retain network
connectivity while leaving class labels fixed.

Branch BFS equals independent endpoint-graph hop counts in all four cases.
Physical compression matches independent Dijkstra on all 1,996,355 original
nodes (maximum difference 6.91e-11 um). All 9,403 seed nodes have zero distance.
57 skeleton exports passed exact readback: lower CC IDs 1–54; upper seed IDs
1001–1003. Attributes `upper_hops` and `upper_path_um`; node measurements are
also saved separately in source-node order. Branch/CC tables, plots, report,
source snapshot and hashes are saved. Analysis/validation/export 27.65 s plus
report finalization. Code: `scripts/test_upper_seed_depth.py`. Original input
hashes unchanged; no annotations, mask reads, graph edits, reclassification,
volume projection, commit or push.

## CC thickness and orientation-gate audit — 2026-11-08

Tim suspects orientation has excessive influence and expects CC thickness
differences. Read-only comparison of all 102 saved upper/lower CCs is complete:
`<paper-root>/analysis/component_radius_orientation_2026-11-08/`.
`scripts/analyze_component_radii.py` separates thickness from total CC size
using sum(L * branch median R) / sum(L), and also measures cached node-radius
distributions with physical arc-length weights. No radius recomputation.

Lower CCs 1–5 have length-weighted branch-radius means **7.57 / 6.29 / 13.85 /
5.30 / 5.02 um**. CCs 1/3 are the dominant bottom structures; CCs 2/5 are the
large middle structures. The thickest bottom CC is distinct, but bottom CC 4
is thinner than middle CC 2; radius alone cannot separate all of them. Cached
node arc-weighted means agree: 7.37 / 6.20 / 13.99 / 5.21 / 4.69 um. The report
plots complete arc-weighted radius distributions and p10–p90 intervals.

The key implementation distinction: initial binary feature-block squared scales
are radius 4, other morphology 1, orientation 1, position 1. But the subsequent
noncapillary subdivision uses **orientation as a hard gate**, with absolute
Y alignment >=0.5125 becoming penetrating regardless of radius. Among transverse
branches, radius is reduced to a binary flag at 4.056 um before upper/lower Y
splitting. Merely lowering the initial orientation weight cannot change this
subtype gate if the capillary split stays fixed. Of 663 thick noncapillary
branches, 379 are axial/penetrating; this describes the gate, not an error rate.

Proposed next comparison: preserve the capillary split, use continuous thickness
in a joint subtype decision, soften direction's role, and use component position
and continuity to select/extend trunk seeds. This remains a proposal. All source
and CC-table hashes unchanged; all arc weights equal saved lengths and all mean
branch radii reproduce prior S/length. Runtime 7.29 s. No new fit, anatomical
annotation use, dense volume read, label change, segmentation, commit or push.

## Lower-category CCs include substantial middle structures — 2026-11-08

After the upper-only inspection, Tim reports that the lower category is less
uniform and contains sizeable middle CCs. Completed the same strict class-only
CC analysis for class 3, with separate read-only connection diagnostics:
`<paper-root>/analysis/lower_transverse_components_2026-11-08/`.
The previous upper-only immediate scope is now extended to lower inspection;
the capillary split and all classification labels remain fixed.

151 lower branches form **54 CCs**. Rank uses the same sum(L * branch median R).
CC 1: 24 branches, 1505.5 um, 35.18% of lower S, global Y center 1107.8 um.
CC 2: 24 branches, 616.4 um, **11.97%**, Y 809.7 um (full Y 793.3–834.8).
CC 3: 3 branches, 251.2 um, 10.74%, Y 1083.7 um.
CC 4: 15 branches, 330.6 um, 5.41%, Y 1068.5 um.
CC 5: 8 branches, 290.6 um, **4.50%**, Y 815.9 um.
Thus substantial middle structures cannot be treated as tiny dust. Top-ten
lower Y centers span 756.9–1107.8 um (upper top ten: 275.0–385.8), containing
77.34% of lower S and 83.29% of cached lower voxels. No anatomical identity is
established for these components.

The frozen rule is exactly reconstructed: after initial noncapillary selection,
radius >=4.056 um, absolute Y alignment <0.5125, and branch-position global
Y >=643.49 um give class 3. The last step forces thick transverse candidates
into two Y groups; it never requires bottom-layer or bottom-trunk connectivity.
This explains why substantial middle structures receive the lower label.

CCs 1 and 3 have a direct short interruption: class-4 branch **8497**, length
2.928 um, median R 8.606 um, absolute Y alignment 0.5774. Global XYZ nm endpoints
(525824,1107200,817920) and (524544,1105920,819200). This is a concrete candidate
for contextual class correction, not an applied edit. CC 2 instead needs at
least 14 intervening branches to reach CC 1 without capillary-like branches;
one minimum-hop path has 898.4 um intervening branch length. These paths minimize
branch-adjacency steps, not physical distance, and infer no parent/flow direction.
CC 4 cannot reach CC 1 in the current noncapillary subgraph, supporting multiple
bottom seed candidates rather than requiring connection to the single largest.

Output includes projections with upper context, size/depth plot, 54 standalone
precomputed component skeletons, exact node inspection coordinates, membership
tables, cached territory counts, neighbors and path diagnostics. Branch/skeleton
CCs agree; every exported coordinate/radius/edge/attribute and unique edge
coverage passed readback. Cached lower counts sum to 10,865,169; score/count
Spearman 0.822. Input hashes unchanged. Analysis/export/validation 27.91 seconds.
Code: `scripts/inspect_lower_transverse_components.py`; source snapshot/report
saved with output. No mask reads, annotation fitting, relabeling, capillary
changes, merging, depth propagation, dense segmentation, commit or push.

## Upper-category skeleton components inspected — 2026-11-08

Tim clarified the immediate scope: **upper_thick_transverse_candidate only**.
Construct CCs from same-category branches sharing junction endpoints, then rank
each by sum(branch length * existing branch median radius). No paths through
other categories, gap bridging, depth propagation, or relabeling. The earlier
upper/lower cleanup proposal is deferred. Keep the capillary split fixed.

Completed output:
`<paper-root>/analysis/upper_transverse_components_2026-11-08/`.
The accepted cleaned graph's 133 class-2 branches form **48 CCs**. Actual skeleton
CCs and the induced branch-connectivity graph agree exactly; shared junctions
with branch owner zero are included. Primary score S = sum(L * median_radius)
has units um^2 and is a size proxy, not literal volume. No measurements or labels
were recomputed and no dense volume was opened.

The top three CCs contain 66 branches, **66.89% of S**, and 71.75% of cached
upper-category assigned voxels. Their global Y centers are 335.2, 330.3, and
379.1 um; their combined central 90% S-weighted Y band is 310.5–392.7 um.
The top ten contain 90 branches, **90.73% of S / 93.38% of cached voxels**, with
Y centers 275.0–385.8 um. Remaining 38 CCs contain 9.27% of S, with centers
spanning Z 443.5–1079.9 um and Y 319.1–638.4 um. This supports the observed
large-component Y layer and scattered small fragments. Large CCs also extend
in Z, and some small fragments lie in the layer: size alone is not a dust rule.
Top-three/top-ten summaries are descriptive, not applied selection thresholds.

Cached branch voxel counts independently correlate with S (Spearman 0.894),
without loading segmentation. These are summed existing branch territories, not
independently computed voxel CCs. The report includes tables, XYZ projections,
size plots, global bounds/centers, branch membership, compact attributed NPZ,
and **48 standalone precomputed skeleton segments** ranked by S. All exported
geometry/radii/attributes and connectivity passed readback, with every selected
edge covered once (16,704 edges). Original graph/fit hashes remain unchanged.
Initial analysis/plots/export took 6.66 seconds; final readback/report was a
separate short pass. Code: `scripts/inspect_upper_transverse_components.py`.
Source snapshots and artifact hashes are saved with the report. No pruning,
junction merging, depth cleanup, new dense segmentation, commit or push.

## Junction centroid/radius probe: no outside centroids — 2026-11-08

Tim expects averaged junction positions to remain inside the vessel and requests
testing actual data, with greater emphasis on the replacement radius. Completed
read-only probe of the accepted cleaned graph:
`<paper-root>/analysis/junction_centroid_radius_probe_2026-11-08/`.
No graph contraction, classification change, or volume projection was performed.

Candidate pairs are directly connected by one topological branch and satisfy
chord <= max(original endpoint node radii); components define groups. No clique
or whole-group-in-one-old-radius constraint. Groups are fixed before any radius
remeasurement. There are 346 candidate links, 315 groups, 661 member junctions:
290 pairs, 22 triples, and one each of sizes 4/5/6. **All 315 mean positions lie
inside both the original and prepared masks.** Max group diameter 16.11 um;
no internal branch cycles. This validates the position calculation on these
groups, not the biological interpretation or rewiring of every candidate.

Recommended replacement radius: physical distance at the fractional mean position
to nearest background voxel center in the SAME prepared mask as cached EDT
(512 nm closing + original hole fill). No old-radius averaging/summing and no
position snapping. Relative to mean old radii: median paired change +0.96%,
median absolute difference 0.080 um, p95 0.582 um, maximum 2.142 um. 37/315 groups
differ by >10%; relative range -10.45% to +28.11%. Interpolated EDT has median
0.012 um / max 0.539 um error against direct fractional measurement; snapping
has median 0.093 um / max 0.651 um error. Raw/prepared masks can differ materially.

Local preparation uses a closing dependency halo and certifies nearest background
components against the known global total of 3426 filled voxels; candidates
larger than this total or touching a real volume boundary are proven exterior.
Crop-distance bounds are checked. All 661 members reproduce cached EDT within
floating-point precision (max double-distance error 0.000687 nm). Synthetic full
volume and six independent real-patch brute-force checks pass. No crop expansion
needed. Runtime 13.11 s, peak RSS 0.69 GiB. Implementation is in
`scripts/probe_junction_centroids.py` and `scripts/preview_junction_centroids.py`.

Separate example-2 probe: current branch 11660 endpoints (original nodes 1790894
and 1801577) have radii 6.557/4.810 um. Mean position global XYZ nm
(835456,434688,1011840) is inside; recomputed radius 6.017 um vs old mean 5.683.
However, their separation 8.949 um exceeds either radius, so this pair is NOT
selected by the current literal rule after its former middle junction became
degree two during stud pruning. This is a grouping-rule issue, separate from
position/radius validity; do not silently widen the rule or claim the pair would
already merge. Source graph and accepted volumes remain unchanged.

## Original classifier selected; cleaned volume export completed — 2026-11-08

Tim rejected the three-group alternative and requested the same workflow as the
previous classified volume, using the accepted stud-cleaned skeleton. Completed.
The frozen
cleaned `hierarchy_k2` assignments are selected; there is no further fitting.
`scripts/project_cleaned_classification.py` runs the existing pipeline with the
cleaned skeleton as an array source, verifies the new graph is exactly identical
to the frozen fit graph, rebuilds branch-volume ownership, and calls the existing
class exporter. Input mask, projection method/100 surface samples, class meanings,
colors, and global registration are preserved. No further pruning/merging occurred.

Output root:
`<paper-root>/analysis/cleaned_classification_volume_2026-11-08/`.
The adjacent `.log` records the run. `branch_run/` is the new branch ownership
run; `volume/` is the classified HDF5 and precomputed export. This is separate
from all earlier experiments. Graph arrays and branch paths exactly match the
frozen comparison graph (SHA256 da186f634be70450d8496cb9c03cf0ee3bd3a9304256972d2694652d4891c545).
Runtime resource bounds are 56 GiB plus 8 GiB reserve on the existing 64 GiB job.

The user asked about parallelization. Nearest-seed queries already use 8 workers,
but seed construction/slab handling/compressed HDF5 I/O and the final count pass
are mostly serial. A saved 30-second sample averaged 1.44 CPU equivalents.
Read depth 8 misaligns with input depth-20 and output depth-10 chunks; depth 40
is a proposed compatible I/O optimization, not applied or benchmarked here.
Other candidates: accumulate counts in the write pass and parallelize independent
chunk compression/writing. Preserve the current comparison settings for this run.

`scripts/compare_classified_volumes.py` verified exact before/after mask identity,
calculated voxel-class transitions, and produced inspected matching full-volume
slices and user-landmark previews. Both status files are complete. All
228,458,601 original vessel voxels are assigned, with zero outside-mask labels
or unassigned vessel voxels. Of these, **14,171,083 (6.20%)** change class; this
is label change, not an anatomical accuracy measurement. New class counts 1–5:
114,629,932 / 27,974,379 / 10,865,169 / 48,232,981 / 26,756,140. The largest
transition is 4,954,260 voxels from penetrating to upper thick transverse.

Example-1 voxel at the requested landmark changes 4 -> 2 and its broad green
patch becomes orange. Example-3 surrounding green/speckled patch becomes orange;
its exact landmark voxel was already class 2. Example-2 center remains class 2
with only a small local boundary change. No junction contraction was performed.

Validation: class counts agree with independent branch-count aggregation; 40
precomputed cutouts pass readback; saved graph fields/class lookup match exactly;
five class skeletons exactly match the frozen accepted k=2 geometry, radii and
classes; registration is unchanged; old output hashes remain unchanged. Branch
ownership took 851.39 s; full rebuild/export 1152.89 s (19 min 13 s), peak RSS
13.01 GiB; comparison/figures 107.41 s. The report, source snapshot and performance
notes are in the output root. Source changes remain local and uncommitted.

## Cleaned-skeleton classification: initial k=2 versus k=3 — 2026-11-08

Tim visually accepted the direct-distance stud cleanup and requested rebuilding
classification on that skeleton, comparing three initial clusters against two,
**without dense segmentation**. Completed experiment:
`<paper-root>/analysis/cleaned_classification_k2_k3_2026-11-07/`.
The directory retains the session date; README records November 8 completion.

`scripts/compare_cleaned_classification.py` rebuilds the graph/measurements, fits
and freezes both variants, evaluates, and exports figures and skeletons. The
orientation helper now accepts an optional run path, preserving its old default.
There are 13,037 new branches, 12,359 fit-eligible; 600 combine multiple old
branches. Retained node geometry/radii are unchanged. Both fits retain the final
old feature weighting: log-radius 4; other morphology 1; orientation 1; XYZ 1.
No anatomical labels, prior caliber assignments or branch-order classes enter
fitting. Generalized k=2 exactly matches the old algorithm on the new data.

On 10,897 confidently annotated eligible cleaned branches, k=2 capillary recall /
noncapillary recall / balanced accuracy are **78.2 / 60.2 / 69.2%**. k=3 with
intermediate+large as noncapillary gives **55.0 / 74.8 / 64.9%**; large-only gives
**98.4 / 27.7 / 63.1%**. Both binary mappings were fixed before evaluation.
Raw k=3 counts are 6,508 / 5,578 / 951; eligible median radii 1.58 / 2.29 / 4.75 um.
The intermediate cluster is 83.8% annotated capillary among matched eligible
members; it is not an anatomical transition class. Silhouette falls 0.300 -> 0.225.
Keep k=2 as the current experimental binary baseline. Three groups are a relative
geometry view, not an improved anatomical binary classifier.

On the exact same 11,258 retained original annotated eligible branches, balanced
accuracy is 69.8% before and 69.7% after cleanup; length-weighted 67.7 -> 67.9%.
Cleanup fixes local artifacts without solving the whole-volume overlap. Old
example-3 branch 11440 is now within new 10207, 148.79 um long, class 2 upper
transverse in both fits instead of class 4 penetrating. Example-1 studs are gone;
internal links 4678/4679 join new 2922, class 5 with k=2 / class 2 with k=3.
Example-2 links join new 11660, class 2. Known mask-contact branch 3992 becomes
3453, still class 4; no mask repair or junction contraction was performed.

Saved `classified_graph.npz` has initial_k2/initial_k3/hierarchy_k2/hierarchy_k3
node attributes, alongside four standalone precomputed skeleton sources, legends,
branch tables, lineage, landmark comparisons, full report and source snapshot.
Shared junction nodes with branch owner zero retain attribute zero; per-class
skeletons include the endpoints. Existing dense segmentation is unchanged and
still belongs to the old skeleton. Focused attribute/export tests: 5 passed.
Fit/input hashes, exact prior-algorithm equivalence, annotation exclusion and
graph preservation checks pass. All 15 skeleton files read back with exact
coordinates/radii and partition all 1,999,547 graph edges once per variant.
Source changes and results remain local/uncommitted; production defaults unchanged.

## Direct-distance stud cleanup completed — 2026-11-07

Tim inspected the 26-junction candidate group and identifies its apparent
junctions as studs or mask faults, with one true junction near global XYZ nm
`(1451771,357728,484919)`. The closest original junction is node 415206.
The false mask contact at `(1399602,323293,514996)` is explicitly out of scope;
its exact volume branch is 3992. User landmarks and a conservative stud screen
are recorded in the earlier examples directory. Do not use this group as
evidence of 26 genuine biological junctions, or collapse its whole vessel path
into one centroid. Original groups may be recorded before pruning, but remaining
junctions must be reassessed after stud removal.

User explicitly requested running **only** the new terminal-to-junction direct
distance rule. Added opt-in `stud_cleanup.py` and `scripts/prune_saved_studs.py`;
the production thinning implementation and scientific cache inputs are unchanged.
The postprocessor keeps factor 2.0, original junction-yardstick calculation,
voxel diagonal allowance and source protected-tip policy. No extra whole-path
containment gate, junction merging, loop opening, new thinning, radius fitting,
classification or volume projection is performed. It preserves at least two arms
at each junction within a pruning round, matching the existing pruner.

Focused tests plus thinning controls: 10 passed. The completed full-mouse run is
under `<paper-root>/analysis/stud_cleanup_direct_2026-11-07/`
with the adjacent `.log` file. Source is the October 17 `mouse_full/skeleton.npz`.
The runner recreates source mask preparation (512 nm closing and enclosed-hole
fill) for width measurements, using Z-independent closing slabs to limit memory,
then prunes a graph copy and exports cleaned/removed skeleton segments 1/2.
The run removed **819 terminal chains / 19,450 nodes** in five active rounds;
a sixth pass found no candidates. Nodes 2,015,805 -> 1,996,355; endpoints
2,555 -> 1,736; junctions 8,921 -> 8,109; branches 14,668 -> 13,037.
One connected component and cycle rank 3,193 are preserved. Preparation counts
match the source exactly (228,458,601 foreground; 5,174,205 closing additions;
3,426 hole-fill additions). Total 587.3 seconds, pruning passes about 38 seconds,
peak RSS 13.12 GiB. Source hash and retained coordinates/radii are unchanged.

`scripts/preview_stud_cleanup.py` generated inspected PNG/PDF comparisons and
`example_validation.json`. Example-1 studs 4611/4612 and example-2 stud 13099
are removed. Example-3 neighboring stud 11573 is also removed (39.98 um chord
vs 42.42 um cutoff), making node 1568387 degree two; link 11440 remains as
continuing geometry rather than an independently bounded topological branch.
The 26-node group has **5 remaining junctions**: 19 former junctions become
degree two and 2 are removed within terminal chains. The true junction 415206
is preserved at degree three. All 146 nodes of known mask-contact branch 3992
remain. The other 4 remaining junctions have not been adjudicated automatically.

Output `skeleton.npz` and node mapping are verified. Standalone precomputed
skeleton segment 1 is retained geometry; segment 2 is removed studs plus their
attachment nodes, not new anatomical class labels. Both were read back and
checked. The removal journal exactly covers the saved removed-node IDs.
The run README, report, code snapshot and implementation manifest document it.
Dense class labels and classification fits are unchanged and need rebuilding
from new branches before a new volume projection. No junction merging occurred.

## Junction-group extent clarified; compactness rule not settled — 2026-11-07

Tim accepts identifying groups before pruning and removing internal paths during
contraction, but challenges the proposed single-original-radius group limit:
a radius-connected chain may itself be an artifact needing cleanup. Do not treat
that additional compactness restriction as an accepted requirement. Distinguish
mutually close junctions from a transitive chain of close neighboring pairs.
A read-only scan of the eight largest directly branch-connected candidate groups
is saved in `analysis/junction_examples_2026-11-07/junction_group_geometry.json`
under the paper directory. The largest has 26 junctions, 25 candidate links,
119.86 um maximum separation and node radii 11.51-20.06 um. It satisfies the
neighbor-pair radius rule, not an all-pairs rule. This is evidence about group
extent only, not biological validity or whether its individual junctions should
be retained. The question is how to clean up such an extended region without
distorting external branch geometry through one-point contraction. No graph or
pipeline changes were made.

## Proposed chord pruning and junction merging probed — 2026-11-07

Tim proposed terminal-to-junction straight-line distance in place of arc length,
and radius-local junction merging with mean XYZ, a newly measured radius and
external-edge reconnection. A read-only numerical probe is saved in
`paper/vessel_paper/analysis/junction_examples_2026-11-07/cleanup_rule_probe.json`
(under the home directory), with `evaluate_cleanup_rules.py` and an expanded
report. No production code/defaults, skeleton or class-volume changes were made.

All three inspected terminal offshoots (4611/4612/13099) would be pruned using
chord distances at the existing factor 2.0. Their maximum excursions also remain
within the thresholds; whole-path containment is a proposed guard against
deleting a long branch whose endpoint bends back toward its junction.
The inspected 3/3/2-node junction groups are recovered using original radii and
direct branch connectivity. Each group and its internal paths fit within an
original junction-radius ball. Mean XYZ positions and all 14 sampled external
reconnections remain inside both original and prepared masks. Physical distance
to background at the mean positions gives prepared-mask radii 13.679/5.856/10.387
um, rather than mean old radii 13.191/5.633/10.440 um.

The pair rule is distance <= max(original radii), not sum of radii. The sparse
candidate audit finds 804 pairs, 573 directly branch-connected, and transitive
groups up to 26 junctions; these larger groups are not anatomically validated.
Future contraction needs a bounded connected region and cycle preservation.
Remove its internal degree-two paths as well as old junctions; only external
neighbors reconnect to the new node. Freeze groups before pruning because
example 2's middle junction becomes degree two after its stud is removed.
These are design checks, not an implemented global cleanup algorithm.

## Three user-selected junction/stud examples inspected — 2026-11-07

Tim provided three global XYZ-nm locations and refined the third during analysis.
Read-only diagnostics, three mask/skeleton close-ups and a report are saved at
`<paper-root>/analysis/junction_examples_2026-11-07/`.
The source graph hash matches the existing classified-volume provenance. No
cleanup, classification refit, production-code change or volume change occurred.

- `(447142,383448,553300)`: exact volume branch 4611/class 4. Terminal
  offshoots 4611/4612 each have 34.83 um path length but 18.01/19.81 um chord
  length. Current final-graph pruning replay gives thresholds 26.19/28.02 um,
  so both survive. The second has no usable neighboring cross-section window
  because both other arms terminate at nearby junctions. Internal class-4 links
  4678/4679 are 4.00/2.73 um and entirely within local junction-radius balls.
- `(835163,434722,1011780)`: exact volume branch 13098/class 2. Links
  13065/13098 (5.44/6.88 um) join three degree-three junctions. Each complete
  link lies within the original-mask radius ball of its first endpoint,
  supporting one logical junction region. Attached class-4 terminal 13099 is
  15.27 um versus pruning threshold 12.39 um; its neighboring short links also
  prevent cross-section sampling. If that terminal is removed and the region
  consolidated, four external arms remain (11532/12637/13135/13136).
- Revised `(1079226,308887,922904)`: exact voxel is adjacent branch 11441/class 2;
  intended class-4 patch is branch 11440, 2.31 um away at its nearest node.
  The link has 13.01 um path length, 9.29 um chord and median radius 10.45 um.
  Its complete path lies within the larger endpoint's original-mask radius
  ball (13.72 um). Its absolute Y alignment .716 exceeds the fitted .512
  boundary, causing the class-4 label. It passes the 7.68 um/five-node gate
  and cannot be terminal-pruned because both ends are junctions.

The original third point was outside the selected mask. Every inspected crop
passes exact class-LUT and binary-foreground checks, so the local patches arise
from branch classification, not export inconsistency. Final plotting extents were
checked against XYZ spacing and all images inspected. Local original-mask EDT
checks support containment without relying on mask closing. Pruning replay uses
the final graph; original per-round individual decisions were not logged. These
are first validation examples for later radius-aware stub/junction cleanup, not
a validated global deletion/contraction rule or permission to change defaults.

## Visual review: terminal studs and broad junctions — 2026-11-07

After inspecting the classified volume and skeleton, Tim reports that most looks
correct, with roughly 30% wrong by eye (an informal impression, not a measured
error rate). General classification tuning is deferred. Two specific structural
issues are recorded for the next experiment: terminal studs on thick vessels
receiving penetrating labels, and very short junction-to-junction paths inside
broad junctions being treated as independent branches.

The source remains the October 17 `pipeline-thinning/mouse_full/skeleton.npz`,
made with `prune_factor: 2.0`; downstream branch/caliber configs load that skeleton
and do not apply their recorded 1.5 setting anew. Current `prune_stubs` only
removes endpoint-to-junction paths. `branch_paths` retains junction-to-junction
paths, however short, and there is no junction-region contraction. The
classification's 7.68 um / five-node gate limits fitting only; excluded branches
still receive predictions and dense labels. Short directions and junction-local
radii can therefore yield misleading penetrating candidates. Individual cases
have not yet been traced to branch IDs or independently verified.

Proposed next work is a separate graph-cleanup experiment on the saved skeleton:
audit terminal-stub candidates relative to the local vessel width, and separately
detect compact connected junction regions for contraction to one logical
junction. Short length alone is insufficient evidence for either operation.
Require mask/geometry support, retain genuine short vessels and capillary loops,
and never join disconnected or merely nearby vessels. Contraction must preserve
all external arms; deleting an internal connecting edge would be the wrong
operation. Keep raw geometry, old-to-new membership and an edit log. Rebuild
branches, measurements and classes before updating dense projection; the existing
branch-ID lookup cannot automatically represent changed topology. Start with
flagged examples and before/after previews, not another full thinning run or a
global increase of the prune factor. No cleanup, fitting or volume changes have
been executed in this review. The session summary and HTML copy contain the same
follow-up; the original code checkpoint remains a frozen pre-review snapshot.

## Session paused with saved handoff — 2026-11-07

User requested a pause and a document summarizing the session. The complete
handoff is saved at
`<paper-root>/VesselEMPy_session_summary_2026-11-07.md`
(with an HTML reading copy). It covers the reference/radius/morphology work,
failed and successful clustering experiments, final candidate classes, export
validation, manuscript status, artifact paths and resumption instructions.
`session_checkpoint_2026-11-07/` alongside it contains a source snapshot,
tracked working-tree patch and manifest. Code changes remain uncommitted.
The volume export and requested artery/vein background analysis are complete.
Work is paused here; do not launch further experiments until the user resumes.

## Spatial candidate classes and custom attribute projection — 2026-11-07

User requested a hierarchical capillary/noncapillary attempt, then upper/lower
thick transverse and penetrating groups using morphology, orientation and
position, followed by node attributes, dense-mask labels and precomputed output.
Added `scripts/classify_spatial_vessels.py` and the independent packaged command
`python -m VesselEMPy project-classes`. The original production stages/defaults,
saved skeleton, graphs and masks are preserved.

Classification artifacts are under
`<paper-root>/analysis/spatial_classification_2026-11-07/`.
The root experiment and `size_initialized/` are failed mixture controls:
full-covariance mixtures, then a size-initialized shared-covariance mixture,
primarily separated short/terminal fragments. Their component radius medians
were nearly identical, and anatomical major-vessel recall was only 4.3%/1.8%
for their all-feature XYZ variants. These do not establish vessel categories.

The usable exploratory geometric rule is in `geometry_rules_trunks/`.
The preceding `geometry_rules/` retains the four-class attempt, which assigned
every transverse noncapillary candidate to an upper/lower group. The refined
version adds a residual fifth class so smaller transverse branches are not
called thick trunks. The hierarchy and weights are explicit assumptions;
these classes were requested, not discovered as five natural populations.

Stage 1 uses log median radius; log length; straightness; radius CV/IQR and
end asymmetry; mean/median radius ratio; mean opening and min/max continuation
angles; min/max endpoint degrees; and continuous min/max neighboring-radius
ratios. It adds undirected chord orientation and normalized branch-centroid
XYZ. Class-derived caliber/hops, redundant diameter/cylinder volume, network
totals and anatomical labels are excluded. Per-volume KMeans2 initializes from
log radius and then fits the joint space: size block variance 4, other morphology
block 1, orientation block 1, position block 1. Higher measured median-radius
component is the noncapillary-like candidate. Scores are distance-based and
are not calibrated anatomical probabilities. This is size-prioritized geometric
clustering, not an equally weighted all-feature mixture or supervised model.

Within noncapillary candidates, independent KMeans2 fits to absolute Y alignment
and log radius define axial/transverse and thicker/thinner groups. Axial branches
become penetrating candidates; thick transverse branches split by Y into upper
and lower; other transverse branches retain class 5. Fitted boundaries here are
alignment 0.5115 and radius 4.3257 um; upper/lower Y centers are 123.88/698.23 um.
These are per-volume fitted values, not proposed fixed biological cutoffs.
Y is a crop-specific depth proxy. No parent/flow direction or arterial identity
is inferred, and no connectivity merging or smoothing is performed.

Fits use the same 13,456 geometry-qualified branches; all 14,668 branches receive
predictions and an eligibility flag. Final counts are 10,549 capillary-like;
225 upper thick transverse; 158 lower thick transverse; 1,808 penetrating;
1,928 other noncapillary candidates. Median radii for the upper/lower groups
are 6.99/5.42 um and median Y positions 108.12/729.77 um. The penetrating group
has median absolute Y alignment 0.799. Subsampling preserves 99.63-99.70% of
semantic assignments on eligible branches; this is repeatability, not accuracy.

Post-fit evaluation on the same 11,282 confidently annotated eligible branches
gives capillary recall 80.57%, combined noncapillary recall 59.08%, balanced
accuracy 69.82%, and noncapillary precision 35.05%. Major-vessel recall is 84.05%
and transition/terminal recall 39.85%. The penetrating class contains 96/115 PA
and 338/508 AV branches; upper thick contains 104 inferred pial candidates, whose
identity is not independent ground truth; lower thick contains 48/117 PCV
branches. These are correlated graph fragments, not counts of biological vessels.
Position does not improve the coarse binary result here: the all-morphology plus
orientation control has balanced accuracy 69.95%. Position is useful for the
explicit upper/lower subdivision. The class names remain candidate descriptions.

The projection implementation is `src/VesselEMPy/attributes.py`. It verifies
source graph/branch-volume stage hashes, class-table coverage and graph identity;
adds `vessel_class` to a graph copy; and performs an exact lookup through the
existing branch-ID volume. Caliber and branch runs have identical graph SHA256
`320ff160c011b8aab680d95f8f473df25d2c78db5cdf0468366e847ee5d321c0`.
No new dense nearest-seed calculation is required. Shared sparse junctions keep
attribute 0 because their original branch owner is 0; foreground voxels retain
the complete saved branch assignment. The existing surface-seed policy, including
its original caliber-derived flags, is inherited; no new class-order cleanup
or dust filtering is applied to the categorical classes.

The new command writes HDF5 plus optional full-resolution Neuroglancer precomputed
compressed segmentation, segment names, and per-class skeletons carrying radius
and class attributes. Export is local, without hosting/publication. The verified
MICrONS registration gives XYZ voxel offset [1102,960,247] at XYZ resolution
[256,256,1280] nm. Full-volume output destination is
`geometry_rules_trunks/volume/`. Projection verifies full input-mask coverage and
reads back two precomputed cutouts per slab, including nonzero regions and crop
edges. Five focused tests pass, including full synthetic round-trip, anisotropy,
nonzero offsets, edge chunks, shared junctions and invalid inputs; existing
pipeline tests give 14 passed, 3 optional-viewer skips. See the run's
`projection.status.json` and `projection.json` for completion and volume counts.

Full-volume export completed in 276.3 seconds. All 228,458,601 selected LCC-mask
voxels receive a nonzero class, with zero labels outside the mask and zero
unassigned foreground. Counts by class 1..5 are 118,566,258; 22,896,518;
9,806,406; 51,451,813; 25,737,606 voxels. Independent aggregation of the original
per-branch voxel counts matches these exactly. Every original graph array is
unchanged; the added node attribute matches branch lookup exactly, leaving 8,921
shared/unowned junction nodes at sparse class 0. All five precomputed skeleton
files deserialize with their correct class attributes. Forty precomputed cutout
read-backs pass. `volume/validation.json` records the final checks and
`volume/classified_mask_slices.png/.pdf` shows slices of the actual output mask.
Precomputed data occupy 332,154,697 bytes; HDF5 occupies 275,859,224 bytes.

## Unsupervised orientation addition, without position — 2026-11-07

User requested adding orientation to the morphology clustering while excluding
position and all classification-derived inputs. Added
`scripts/cluster_orientation_morphology.py` with separate `self-check`, `fit`
and `evaluate` stages. Artifacts are in
`<paper-root>/analysis/orientation_clustering_2026-11-07/`.
The same 13,456 geometry-qualified branches and frozen 8D geometry baseline are
used, including unmatched branches. Fits use no human annotations, caliber
classes, seed hops, neighboring-caliber ratios, or XYZ/depth coordinates.
Annotations are overlaid only after the fit archive is frozen and hashed.

Direction is the physical-coordinate endpoint chord, treated as an undirected
axis: five orthonormal coordinates of the traceless tensor `u u^T - I/3`.
Its squared distance is `2*(1-(u dot v)^2)`, so reversing a branch or rigidly
rotating the volume preserves distances. Center the orientation block and
divide by one common scalar; do not standardize its components separately.
The primary block has total variance 2, prespecified for two angular degrees of
freedom. Weights 1 and 4, orientation alone, arc-length-weighted PCA directions,
shuffled branch/orientation association, and isotropic random directions are
controls. No weight or cluster count is selected by anatomical agreement.
All eligible chords are nonzero; chord/PCA axes differ by median 4.41 degrees
and p95 15.66 degrees. Reversal, scale, translation, and rigid-rotation checks
pass, including a distance check on the actual volume.

KMeans k=2..6 selected by original-feature silhouette still chooses k=3 for
geometry plus orientation at every tested weight and with PCA directions.
The primary partition preserves 99.05% of baseline assignments after matching
arbitrary cluster IDs (ARI 0.966); resampling ARIs are 0.989-0.996. The anatomy
association is essentially unchanged. Orientation-only KMeans selects k=6 at
the tested upper bound; this is a directional partition, not evidence for six
biological classes. Its silhouette 0.300 is only modestly above an isotropic
direction control (0.279), and its resampling ARIs are 0.785-0.871.

There is an interpretable orientation signal: orientation-only C2 aligns with
volume Y (median absolute alignment 0.929). It contains 72/115 PA branches
(62.6%), 333/508 AV branches (65.6%), 16/117 PCV branches (13.7%), and 1,482/9,581
capillary branches (15.5%). These are matched graph branches, not biological
vessel counts. Nevertheless, capillaries comprise 72.8% of this cluster's 2,035
confidently annotated branches. Transition/terminal branches overlap strongly
with capillary directions. Y is used here only for post-fit interpretation;
the feature encoding does not privilege that coordinate axis.

As a secondary binary diagnostic, assigning the larger-median-radius component
of a two-component GMM to a noncapillary candidate changes capillary/noncapillary
recall from 94.25%/38.45% (8D geometry) to 93.54%/40.62% (+orientation), and balanced
accuracy from 66.35% to 67.08%, on the same 11,282 annotated branches. PCA-axis
orientation gives 67.21%; shuffled orientation gives 66.24%. This is a small
change and remains below the previous log-radius KMeans balanced accuracy of
69.98%. The binary interpretation is an explicit radius-based assumption;
multicluster discoveries retain neutral IDs.

Original-space HDBSCAN still finds no clusters at the prespecified settings.
5D UMAP HDBSCAN with orientation yields one large 12,769-branch group and a
137-branch group, leaving 550 unassigned; UMAP density gaps do not establish
anatomical separation. The controls support orientation enrichment of PA/AV
branches but do not establish a clean capillary/noncapillary partition from
this feature addition. Main figures: `orientation_overview.png/.pdf`,
`orientation_cluster_composition.png/.pdf`, and `orientation_distributions.png/.pdf`;
weight/PCA/shuffle and embedding-seed figures are also saved. Per-branch IDs,
cluster profiles, subtype composition, binary diagnostics and fit/evaluation
JSON are available. Cached-geometry fitting took 112 seconds, evaluation and
plots approximately 10 seconds. No EDT, volume, skeleton or production-default
recomputation or changes were needed.

## Common-cohort comparison of tested categorization methods — 2026-11-07

User asked which tested method most closely matches How's annotations. Compared
saved predictions and frozen radius rules on the same 11,282 geometry-qualified,
confidently mapped branches: 9,581 capillaries and 1,701 non-capillaries (740
PA/AV/PCV plus 961 transition/terminal). Inferred pial, mixed and unmatched
branches are excluded. Results are `common_cohort_method_comparison.json/.csv`
in the existing `unsupervised_morphology_2026-11-07` analysis directory.

Using balanced accuracy (mean of the two class recalls), the best overall
tested method is the supervised geometry/context/orientation/position model:
80.67%, with capillary/non-capillary recalls 87.26%/74.07%. These are earlier
spatially held-out predictions restricted to the common cohort; that model
does not satisfy the user's chosen annotation-free primary-geometry design.

Among tested per-volume unsupervised binary rules, log-radius KMeans is highest
at 69.98%, with recalls 81.34%/58.61% and non-capillary precision 35.80%. It
therefore increases detection at the cost of relabeling 18.66% of capillaries.
10D GMM without seed-derived hops gives 67.62% balanced accuracy and recalls
92.80%/42.45%; 8D GMM also excluding neighboring-caliber ratios gives 66.35%
and 94.25%/38.45%. Original radius KMeans gives 56.53% and 99.89%/13.17% on
this eligible subset. Fixed radius 3.5 um applied to the branch p75 gives
66.46% and 97.46%/35.45%, but is not a per-volume adaptive boundary.

This ranking uses existing/default decision rules, not a label-optimized
threshold search. Cross-section pilot methods are not ranked directly against
these full-network methods because they measured a smaller stratified subset.
Reference matching and single-volume limitations remain. No production method
was selected or changed.

## Feature provenance clarification: primary morphology — 2026-11-07

User raised circularity concerns about caliber and branch-depth metrics in the
multidimensional analysis. Audited every input in
`analysis/unsupervised_morphology_2026-11-07/feature_provenance_audit.csv` under
the paper directory. `relative_radius` uses the measured branch median EDT
radius, not `caliber_class`. Neighbor-radius ratios also use continuous measured
radii, not class labels. Radius CV/asymmetry and straightness are geometric
summaries; junction/continuation angles are neighborhood summaries with explicit
quarter-arc and extremum conventions, not established parent/child identities.

`hops_to_large_caliber` does depend on a prior KMeans partition and must be
excluded from the primary morphology-discovery feature set. It is distance to
class-defined seeds, not independent anatomical branch order. The existing
10D control removes it; the 8D control also removes neighboring-radius ratios.
All eight remaining inputs are independent of earlier class assignments,
although three are junction-angle summaries rather than direct single-branch
measurements. Measurement choices (EDT, mask preparation, skeleton and branch
definitions, aggregation windows) still require explicit documentation.

For subsequent morphology discovery, prioritize measurements and shape
summaries, test geometric neighborhood summaries as a separate addition, and
exclude all features derived from a prior vessel classification. Preserve
cluster IDs until anatomical evaluation. The earlier two-cluster binary scores
used the larger-median-radius group as a non-capillary candidate; that is an
explicit interpretation assumption, not an independently discovered biological
identity. No new computation or change to original results was needed for this
audit; no production defaults changed.

## Unsupervised multidimensional morphometrics / UMAP — 2026-11-07

User requested an analysis analogous to Sager et al., *Spatial and morphological
organization of mitochondria in neurons across a connectome*, Science 2026,
DOI 10.1126/science.ads6674 / PMC12906887. Figure 2 reports a 21-dimensional
morphometric representation, z-score normalization, unsupervised UMAP and
anatomical density overlays; supervised random forests are a separate step.
Checked the primary PubMed figure caption and authors' embedding notebook at
ClarkLabCode/MitochondrialMorphologyPosition commit
`a1874cfa9d8af2cda70fca3f8bfa1efe5c9d684e` (UMAP seed 13/default parameters).
Relevant method excerpts are saved in the paper's references directory.

Added `scripts/cluster_vessel_morphology.py`; artifacts:
`<paper-root>/analysis/unsupervised_morphology_2026-11-07/`.
The `fit` stage accesses only geometry/connectivity, then freezes its outputs;
`evaluate` overlays How's labels afterward. No supervised classifier, annotation
weights, cortical axis or global XYZ/depth enters the fits. Original results
and production categorization remain unchanged. All group counts refer to our
correlated graph branches, not independent biological vessels.

Initial representation has 11 features: radius/length relative to their volume
medians; straightness; radius CV and end asymmetry; mean opening and minimum/
maximum end-continuation angles; maximum/minimum neighboring-caliber ratios;
and graph hops to large-caliber seeds. Seed radii are clustered independently
in the current volume, without a fixed micrometer cutoff. Positive size/ratio
features use logs, variation/hops use log1p, then all features receive per-volume
z scores. Raw-feature z scores are a sensitivity control. Volume totals and
algebraic duplicates such as diameter/cylinder volume are excluded.

Quality filtering is geometry-only: length >=6 times maximum voxel spacing
(7.68 um here), with >=5 skeleton nodes. This retains 13,456 of 14,668 branches;
KMeans on all branches is also evaluated as a short-fragment sensitivity check.
The eligible annotated subset contains 9,581 capillaries, 740 PA/AV/PCV branches,
961 transition/terminal branches; 1,907 unknown, 187 inferred pial and 80 mixed
branches remain in the unsupervised fit but are outside primary binary scoring.

Prespecified comparisons: KMeans k=2..6 selected by silhouette in original
feature space; full-covariance Gaussian mixtures k=1..6 selected by BIC;
HDBSCAN in original space and in a separate five-dimensional UMAP. Two-dimensional
UMAP is a display, with seed/neighborhood/raw-transform controls. HDBSCAN uses
1% of eligible branches as minimum cluster size and min_samples=15. All
multi-cluster groups retain geometric IDs; no anatomical majority mapping is
used to claim classifier accuracy. For two-cluster methods only, the group
with higher median radius is called the non-capillary candidate.

Findings and controls:

- Initial 11D KMeans favors four groups (silhouette 0.196 versus 0.079 after
  independently shuffling features). Repeated 80% subsets recover the four-group
  partition with adjusted Rand 0.989-0.992. Stability is not anatomical validity.
  Groups describe large/smooth branches, short/variable branches, and two broad
  small-vessel groups differing in length and angles. Large/smooth group has
  690 branches; among its 479 confidently mapped capillary/major/transition
  members, 81.4% are non-capillary. The short/variable group has 1,113 branches,
  but 779 are unmatched, so its biological identity remains especially uncertain.
- BIC prefers six Gaussian components within the tested 1..6 range, at the
  upper bound; this does not establish six natural biological populations.
  Original-space HDBSCAN returns no clusters under these settings. HDBSCAN
  after 5D UMAP separates 345 predominantly large-caliber branches from the
  remaining 13,111; this split is stable across two seeds, but captures only
  12.6% of the confidently mapped non-capillaries at 99.9% capillary retention.
- A detached large-vessel island in the first UMAP could be reinforced by
  the discrete hop-to-caliber-seed feature. Added a separately recorded control
  removing that feature (10D), then removing neighboring-caliber ratios too
  (8D). The detached island becomes part of a continuous broader region;
  KMeans favors three groups with resampling ARI ~0.98-0.996. Major vessels
  remain enriched toward one end, but narrow majors and transition/terminal
  branches overlap substantially with capillaries. Original-space HDBSCAN
  still finds no clusters; after 5D UMAP it assigns only 62.2% / 37.9% of points
  to six / nine groups. Do not interpret those embedding-derived groups as
  established biological types or hide their unassigned fractions.
- Forcing two 11D KMeans groups performs poorly anatomically: non-capillary
  recall 66.5% but capillary recall only 46.8%. Two-component GMM gives 43.0%
  non-capillary recall / 92.7% capillary recall, versus the frozen radius KMeans
  13.2% / 99.9% on this same eligible reference subset. These operating points
  have different false-positive rates and are not interchangeable successes.
- `ranking_diagnostic.json` distinguishes ranking from cutoff effects. Combined
  non-capillary ROC AUC is 0.748 for radius, 0.756 for 11D GMM, 0.769 without
  seed hops, and 0.756 for 8D. At >=98% capillary recall the corresponding
  non-capillary recalls are 30.3%, 31.0%, 24.5%, 27.3%. Major-only AUC actually
  falls from radius 0.901 to GMM 0.794-0.843. Thus there is no demonstrated
  large binary-classification gain from this unsupervised experiment.

Interpretation: the user's high-dimensional approach reveals reproducible
geometric organization, but the tested cached features do not yield a clean,
complete capillary/non-capillary partition. Data-driven geometric groups and
biological categories need not coincide. Future feature work should add actual
new shape information rather than tune embeddings to produce attractive islands.
Keep the annotations as evaluation references and preserve the per-volume
unsupervised requirement. Do not promote this experiment as a production method.

Figures (PNG/PDF): `umap_overview`, `anatomical_density_overlays`,
`umap_feature_maps`, `embedding_sensitivity`, `cluster_annotation_composition`,
`cluster_geometry_profiles`, `artery_vein_overlay`, and `context_ablation`.
CSV/NPZ/JSON preserve feature matrices, branch assignments, cluster profiles,
selection criteria, resampling checks, timings, versions and frozen hashes.
Annotation permutation leaves input features unchanged; uniform rescaling of
geometry and spacing preserves features/eligibility; coordinate-rotation checks
pass. These are geometry invariance checks, not re-voxelization tests.
UMAP trustworthiness on a 1,800-point diagnostic sample is ~0.89 versus PCA 0.81.
Initial fitting took 98.4 s, evaluation/figures 16.2 s, context controls 68.3 s.
No mask, EDT, skeletonization or dense segmentation recomputation was needed.

Optional pinned packages are isolated in `.tools/analysis-highdim`:
umap-learn 0.5.7, numba 0.61.2, llvmlite 0.44.0, pynndescent 0.5.13; the existing
numpy/scipy/scikit-learn environment was not modified. Reproduce using project
Python and script modes `self-check`, `fit` (new output directory), `evaluate`,
`ablate-context`, then `rank-diagnostic`.

## Categorization design constraint: adapt to each volume — 2026-11-07

User prefers an explicit geometry-based, unsupervised capillary/non-capillary
method that retains KMeans's adaptation to each input volume. Do not replace
it with a classifier trained on How's anatomical labels or rely on MICrONS's
absolute position, depth, or fixed cortical orientation. Reference annotations
are for evaluation of this categorization method, not fitting its coefficients
or classification boundaries. Prior supervised experiments remain exploratory
tests of whether the measured features contain information, not the chosen
pipeline design or evidence of an equally performing rule-based method.

The next candidate should use a small set of relative, dimensionless geometry
descriptors (caliber relative to the volume, neighboring-caliber ratios, and
within-branch caliber variation), fitted independently to each volume. Local
tangent relationships can be tested separately without a fixed anatomical axis.
Keep caliber-only KMeans as the comparison. Check scale/rotation invariance,
resampling stability, and sensitivity to short graph fragments in addition to
annotation agreement; adaptation alone does not guarantee anatomical validity.
No new production categorization method has been implemented or accepted.

## Artery-versus-vein morphology exploration — 2026-11-07

User explicitly requested a background agent to compare labeled arteries and
veins using our morphology. Added `scripts/analyze_artery_vein_morphology.py`,
reading only the existing branch-feature table and cross-section pilot.
Results: `<paper-root>/analysis/artery_vein_morphology_2026-11-07/`.
No masks, EDT, skeletons, topology, production code, or classifier defaults changed.

Primary comparison uses 135 PA versus 575 AV graph branches, with 115/507
remaining at length >=8 um and >=5 nodes. The 147 PCV branches enter only a
separate secondary comparison. These counts are correlated graph subdivisions,
not the paper's 21 PA, 46 AV, and two PCV biological vessels.

- PA/AV radius and orientation distributions overlap: medians 3.806/3.584 um
  and absolute Y alignment 0.886/0.914. The strongest single intrinsic feature
  is branch length: full-cohort medians 53.74/30.74 um, separation AUC 0.673.
- Among quality-filtered branches, 115 unique PA/AV pairs matched to within
  `abs(log(radius ratio)) <=0.1` have median lengths 60.71/31.39 um and length
  AUC 0.778. Radius CV is 0.117/0.094, AUC 0.667, but much of that CV effect
  disappears when branch length is also controlled.
- Adding a length-ratio caliper of `abs(log(length ratio)) <=0.25` leaves
  82 pairs. The strongest remaining feature is maximum end-continuation angle:
  medians 162.31/154.63 degrees, AUC 0.692; mean junction opening angle has
  AUC 0.627. A 180-degree outward opening means straight continuation.
  These are root-free geometric angles, not inferred artery/vein flow angles.

Fixed logistic and shallow boosted models use five spatially grouped folds
of 24 XZ columns spanning full Y, with training centroids within 20 um of test
centroids removed. Intrinsic feature sets exclude absolute position and
orientation; the latter enter separate controls. Boosted PA-vs-AV held-out
ROC AUC (all branches / length-filtered) is 0.621/0.662 for radius alone,
0.716/0.749 for intrinsic shape without absolute radius, 0.763/0.803 for
caliber plus intrinsic shape, 0.784/0.809 with graph context, 0.778/0.806
with orientation, and 0.794/0.824 with orientation and Y position.
Logistic caliber-plus-shape AUC is 0.621/0.751, showing model and short-fragment
sensitivity. For boosted caliber-plus-shape, descriptive spatial-column
bootstrap intervals are 0.691-0.836 / 0.749-0.848; these intervals do not estimate
independent-vessel or animal uncertainty. AUC is not percent correctly classified.

PA versus AV+PCV yields boosted AUC 0.743 for caliber+shape, 0.753 with graph
context, and 0.845 with orientation+position. The positional improvement can
reflect the separate deep PCV territory and does not establish intrinsic A/V
geometry. The existing cross-section pilot has only 16 PA, 54 AV, and 18 PCV
usable branches. PA/AV elongation medians 1.411/1.438 overlap (unweighted AUC
0.500; stratum-weighted 0.545), so it provides no clear elongation distinction.

Interpretation: branch length and junction continuation are promising morphology
associations in this volume. Human labels train only the diagnostic models;
there is no production A/V classifier. Automatic correspondence, anisotropic
sampling, graph branch definitions, and spatially correlated subdivisions can
contribute to differences. A biological vessel can cross held-out columns;
true whole-vessel validation is unavailable because exported subset connected
components are not biological vessel IDs. No independent-volume generalization
or causal artery/vein morphology claim is made.

Artifacts include branch/subtype tables, radius/length matches, per-fold and
pooled held-out scores/predictions, 500-replicate spatial-column bootstrap
intervals, the pilot comparison, provenance/validation JSON, and PNG/PDF figures
`morphology_distributions`, `controlled_morphology_effects`, and
`spatial_holdout_comparison`. Input hashes and unique row/fold/matching checks
pass; plots inspected. The complete analysis took 20.57 s using cached data.

## Morphology distributions against How's anatomy — 2026-11-07

User requested the reverse comparison: group our branch/node measurements by
How's anatomical annotations and look for structure beyond radius. Added the
experimental `scripts/analyze_morphology_by_annotation.py`. Results are in
`<paper-root>/analysis/morphology_annotation_2026-11-07/`.
No production defaults, skeletons, topology, or original masks were changed.

Metric audit against VesselExpress's graph-analysis Methods and official source:

- Saved already: branching-point count, terminal-point count, total network
  length, and segment length. Branch-point degree is recoverable from edges.
- The current branch output stored median radius, not the paper's mean EDT
  diameter. This experiment exports twice the mean node radius, straightness
  (endpoint chord / path length), its reciprocal, and cylinder volume
  `pi * mean(radius)^2 * length`. Cylinder volume is a proxy, not a measured
  per-branch voxel volume; it adds no independent information beyond radius
  and length. Network totals cannot classify branches within one component.
- Saved angles used a single edge at each junction. New outward pairwise angles
  use the first 25% of each branch's physical arc, with interpolation. They
  avoid choosing a flow direction or DFS parent and therefore are not an exact
  reproduction of VesselExpress's predecessor-based angles.
- `vessel_express_metric_audit.csv` documents the nine metric families, scope,
  prior availability, and differences; `vessel_express_source_check.json`
  records the DOI and versioned official implementation checked.

All 14,668 branches now have `branch_features.csv`, including the core geometry,
node-radius variation/asymmetry, neighboring-branch radius ratios, graph hops
to our radius >3.5 um branches, and orientation/position. `node_samples.csv`
contains 16 equal-arc target samples per branch; these are correlated samples,
not independent anatomical observations. Full node radii remain in graph.npz.
`point_correspondence.npz` caches the in-mask point matching for later reuse.

Matching reproduces the earlier binary counts exactly: 9,920 capillary and
2,221 non-capillary branches, with 2,527 unknown. Subtype purity >=90% gives
857 PA/AV/PCV branches (135/575/147), 1,009 transition/terminal branches,
256 inferred pial branches, and 99 mixed non-capillaries. Pial/mixed/unknown
are excluded from the primary analysis. The earlier 832 major-branch radius
diagnostic additionally required usable reference radius attributes; the new
857-label analysis does not need those attributes. These are counts of our
graph branches, not independent biological vessels.

Observed patterns:

- Major branches have median radius 3.84 um, length 32.16 um, straightness
  0.759, and mean junction opening 123.0 degrees; capillaries have 1.81 um,
  57.97 um, 0.712, and 116.1 degrees. Short graph fragments partly influence
  these unconditional comparisons; no anatomical branch merging was done.
- Among 365 major branches with radius <=3.5 um, one-to-one capillary matching
  within a log-radius caliper of 0.1 gives nearly identical radius distributions
  (both medians 2.604 um). Straightness, length, and opening angle then provide
  only weak univariate separation: direction-adjusted ROC AUC 0.564, 0.552,
  and 0.531. Node-radius variation and radius-seed hops also overlap strongly.
- Direction and position retain stronger patterns in those same radius-matched
  pairs: absolute Y-axis alignment medians 0.862 major / 0.363 capillary,
  separation AUC 0.779; local Y coordinate AUC 0.801. Y is a cortical-depth
  proxy, not distance to a reconstructed pia. Across all subtypes, PA/AV
  alignment medians are 0.886/0.914, while PCV is 0.386 and deeper (median
  local Y 810.8 um). Thus the major-vessel group contains different anatomical
  geometries; direction alone cannot distinguish PA from AV.
- Unsupervised PCA shows substantial overlap, especially transition/terminal
  versus capillary. It is a descriptive projection, not a recovered anatomy
  classifier or evidence of two naturally separated classes.

Additional explicitly supervised diagnostic: fixed gradient-boosted models,
no hyperparameter search, five folds of 24 XZ columns spanning the full Y axis.
Remove training centroids within 20 um of test centroids and fragments sharing
a test capillary reference ID. Primary PA/AV/PCV-versus-capillary pooled held-out
ROC AUC is 0.900 for median radius, 0.898 for mean radius, 0.907 for radius plus
core geometry, 0.925 after node/graph context, 0.953 with orientation, 0.951
with Y position, and 0.968 with both. Corresponding combined non-capillary
(including transition/terminal) AUCs are 0.754/0.767/0.772/0.839/0.860/0.881/0.889.
These AUCs are ranking measures, not percentages of correctly labeled branches.
Human labels train only these diagnostic models, never the measurements or PCA.
This is one-volume exploration with automatic correspondence: biological major
vessels may cross spatial folds, and anatomical position may not transfer to
other volumes. No production classifier or artery/vein predictor is installed.

Sensitivity to excluding length <8 um or fewer than five nodes retains 9,564
capillary and 737 major branches. Primary AUC remains 0.895 radius, 0.926
node/graph context, 0.951 with orientation, and 0.967 with orientation + Y.
Radius-matched orientation separation is 0.794 on 338 pairs. Thus the direction
pattern persists after removing very short fragments; straightness/angle
separation remains weak. Full sensitivity artifacts are in
`length8um_sensitivity/`.

Standalone PNG/PDF figures: `distributions`, `radius_controlled_patterns`,
`subtype_orientation_position`, `morphology_pca`, and `heldout_feature_comparison`.
CSV/JSON outputs preserve distributions, all feature definitions, per-branch
held-out predictions, scores, model settings, split/exclusion rules, and hashes.
Analytic checks passed for straight/bent branches, diameter/volume units, and
interpolated quarter-arc angles. Network lengths and junction/endpoint counts
match the saved metrics; original graph/branch/metric SHA256 checks pass.
Geometry took 3.66 s, correspondence 18.34 s (14.82 s mask read), total measurement
32.62 s including exports/hashes, peak RSS 11.27 GiB within the 64 GiB job.
The final analysis/figures/sensitivity run took 20.72 s. No EDT or tracing rerun.
Reproduce with project Python and script modes `self-check`, `measure` (new
output directory), then `analyse`.

## Representative-radius pilot with human anatomical reference — 2026-11-07

User requested mean/median branch aggregation crossed with EDT, mesh-surface
distance, and normal-plane cross-section radius definitions, including costs and
comparison to Javier How's human vessel annotations. Added the experimental
`scripts/compare_radius_methods.py`; production defaults and accepted graph,
skeleton, mask, and segmentation artifacts are unchanged.

Results: `<paper-root>/analysis/radius_methods_2026-11-07/`.
Files include full branch summaries, the deterministic sample plan, per-node
measurements, branch-level pilot measurements, reference correspondences,
confusion matrices and scores, threshold-independent ranking scores, timing and
provenance JSON, analytic checks, and `comparison.png` / `comparison.pdf`.

Registration and reference:

- The public `wei2024/minnie/bv/info` mip0 metadata supplies global XYZ offset
  `(282112, 245760, 316160)` nm. Reverse our local ZYX positions and add this
  offset; no fitted transform. Six sampled blocks (73,728 voxels) match the
  original local mask and public CloudVolume data exactly.
- All anatomical subset vertices match morphology-v7 coordinates exactly.
  Its 9,292 valid capillary BranchIDs cover 450,417 nodes, with zero overlap
  with the 74,535 nodes in the non-capillary subset union; 11,540 nodes are
  left unknown. BBs' pial identity remains an inference from the paper/geometry.
- Correspondence uses 16 interior arc positions per branch. Nearest-reference
  distance must be <= max(1.5 um, local cached EDT radius), and the connecting
  line, sampled at <=256 nm steps, must remain inside the unmodified LCC mask.
  Require >=80% coverage and >=90% binary label purity. This retains 12,141
  branches (9,920 capillary; 2,221 non-capillary); 2,527 remain unscored.
  Also report strict 1.0/1.5/2.0 um matching sensitivity. Fixed 1.5 um matching
  preferentially loses wide vessels with displaced centrelines. Automatic
  correspondence is not manual branch-to-branch ground truth.

Measurements and findings:

- Cached radii: 2,015,805 nodes, 14,668 branches. All-node mean/median/p75
  aggregation takes about 1 second. Refit KMeans mean vs original median
  changes 71 labels (640 vs 585 larger branches). On the matched full graph,
  balanced anatomical accuracy changes from 60.6% to 61.5%; at radius 3.5 um,
  from 67.9% to 69.0%. These are modest differences, not anatomical validation.
- Pilot selection uses only existing radius strata, never human labels: 64
  random branches in each of seven bins, restricted to length >=8 um and
  >=5 nodes. All 448 branches have six equally spaced interior arc samples
  (2,688 nodes). Normal planes use local physical-coordinate PCA tangents.
- Compare unsmoothed local marching-cubes nearest triangle distance, average
  shortest/longest sampled opposite-chord half-widths, and mean/median of 64
  radial exits (32 opposing pairs), each with branch mean and median. Rays use
  trilinear occupancy at 0.5 and 128 nm steps; truncated/cropped rays are invalid.
- The cached EDT used explicit 512 nm closing and hole filling. Reproduce this
  locally with halos: all 2,688 local EDT values equal the cache exactly.
  Joint section/tangent quality leaves 374 branches; 344 also match reference
  labels (197 capillary, 147 non-capillary). Comparisons use identical valid
  positions and inverse stratum weights. Exclusions affect generalizability.
- At fixed radius 3.5 um, paired-pilot balanced accuracy: EDT median 64.8%,
  EDT mean 65.0%, mesh median 62.5%, short/long average then branch mean 67.4%,
  radial median then branch median 68.6%. The last raises non-capillary recall
  from 30.7% to 42.6%, while capillary recall drops from 98.8% to 94.6%.
- Threshold-independent ROC AUC is ~0.72: EDT median 0.721, EDT mean 0.723,
  short/long average then mean 0.725, radial median then median 0.707.
  Thus the cutoff improvement does not establish better class separation;
  changing radius scale explains part of it. KMeans balanced accuracy remains
  approximately 60-62%. Transition zones remain especially poorly recognized
  by size alone. Do not rename these size classes as verified biological types.

Cost and validation:

- Pilot measurement total 166.9 s: crop reads 18.9 s, closing/filling 116.7 s,
  EDT checks 5.1 s, local mesh/locator construction 12.9 s, mesh queries 0.2 s,
  and cross-section sampling 2.6 s. Remaining time includes imports/overhead.
- Extrapolation of measured phases on one process: about 20 min for six nodes
  on all 13,373 eligible branches; about 7 h for every node of those branches.
  These are estimates, not completed full-network measurements. Reusing crop
  preparation and meshes could reduce cost. No global EDT or skeleton rerun.
- Foreground-path registration check: 16.5 s, peak RSS 11.16 GiB (reads the
  10.68 GiB mask once), within the 64 GiB Misha job allocation.
- Analytic circular, elliptical, off-centre, and oblique anisotropic tubes
  check ray geometry, truncation rejection, and nearest mesh distance. All
  passed. Physical anisotropy produces measurable mesh discretization error.

Reproduce with project Python and the script modes `self-check`, `prepare`,
`measure`, `refine-matches`, and `summarize`, each with `--output <new directory>`.
`measure --limit 32` benchmarks a spread of samples; subsequent `measure` resumes
the remaining sample plan. Defaults point to the recorded local input files.
The experiment is exploratory, with no held-out performance claim or fitting
of thresholds to the human labels. Keep original radius/classification defaults
pending a clearer definition of the desired biological target.

Follow-up diagnostic: user asked whether missed non-capillaries reflect radius
measurement, branch definitions, or clustering. Transferred How's exported radius
attributes onto the same 16 branch positions, retaining the in-mask path check
and requiring >=13 valid, same-label reference samples. Outputs are
`reference_radius_diagnostic.csv` and `failure_attribution.json` in the same
experiment directory. This leaves 12,102 matched branches, including 2,186
human non-capillaries. Their detection fractions are 21.13% with our branch EDT
median and the original KMeans cutoff (5.204821 um), 37.28% with the same radius
at 3.5 um, 39.39% with our branch EDT mean at 3.5 um, and 42.96% with the mean
of mapped reference export radii at 3.5 um. Reference-export radii still identify
only 18.49% of transition branches and 64.16% of major branches at that cutoff.
Thus classification cutoff has a clear effect, but the anatomical definitions
remain incompatible with a single transferred size threshold even using the
reference measurements. This is a joint measurement/reference-pooling check,
not a pure branch-boundary ablation; the latter remains unquantified. The missed
major branches have median length 37.2 um versus 28.7 um for detected ones, so
the misses are not simply dominated by shorter fragments. No defaults changed.

Major-vessel-only follow-up: `major_vessel_diagnostic.csv` assigns the dominant
anatomical subset to the previously matched major branches; explicit PA/AV/PCV
subsets cover 832 branches, excluding inferred pial and uncertain assignments.
Their original KMeans larger class detects 272 and misses 560. Of those misses,
207 already have our median radius between 3.5 and 5.204821 um; 44 have our
median <=3.5 but mapped reference mean >3.5; and 309 are <=3.5 in both summaries.
This is a sequential diagnostic partition, not independent causal percentages.
The reference/our branch means correlate at 0.946; the median paired difference
is 0.101 um and median ours/reference ratio is 0.970. PCVs show larger relative
differences than PAs/AVs. See `major_vessel_failure_summary.json` for subtypes.

Agreement between two EDT summaries does not establish the true physical
caliber: both can emphasize a narrow axis or an off-centre skeleton position.
For matched PA branch 875, our full-branch EDT median is 2.636 um, mapped How
radius 3.096 um, and the pilot short/long average then branch median is 4.221 um
(same-location EDT median 2.749 um). Six usable pilot branches have both our and
reference radii <=3.5; two exceed 3.5 with the cross-section measurements.
For the pilot restricted to 86 confidently matched PA/AV/PCV branches and 197
capillaries, weighted ROC AUC improves from 0.858 (EDT median) to 0.900
(short/long average then branch median). At the fixed 3.5 cutoff, major recall
increases 62.1% to 70.4%, with capillary recall decreasing 98.8% to 91.4%.
Thus cross-section measurements are more promising for major-vessel detection
than the earlier combined non-capillary score suggested. These remain pilot
estimates without held-out validation; see `confirmed_major_pilot_scores.json`.

The group's existing `transition` key includes ACT/CVT/deepCVT and all terminal
PA/AV/PCV zones; interpret it as transition/terminal, not only ACT/CVT. Major
vessel identification in How uses cortical position/course and ring-like SMC
coverage, with a diameter/path rule for PCVs; downstream transition assignment
does not establish these root labels. Current radius-only KMeans uses none of
this context. A connectivity check of the exported PA/AV/PCV subsets is saved
in `reference_major_continuity.json`, but their 27/102/104 connected components
are not the paper's 21/46/2 biological vessels. Fragmented exports and junction
membership preclude a clean whole-vessel continuity test from these subsets
alone. No inference that every small section is connected to a large seed has
been established. Original inputs and production settings remain unchanged.

## Mouse caliber comparison with a fixed radius threshold — 2026-11-07

User requested a capillary/noncapillary comparison of the existing two-class
partition with the hard threshold used by Ji et al. (2021), before attempting
artery/vein classification. Added `scripts/compare_caliber_threshold.py`, a
saved-graph analysis with branch CSVs, a disagreement table, summary/provenance
JSON, and PNG/PDF figures. No skeletonization or dense projection is required.

Input: `<shared-root>/pipeline-thinning/mouse_full_caliber`.
The original `caliber_class` is compared against branch median radius <= 3.5 um
(capillary-sized) versus > 3.5 um (noncapillary-sized). Projection labels, the
21 sandwich corrections, and voxel dust filtering are excluded from this
comparison. Source hashes match the saved graph-stage manifest.

- 14,668 branches; KMeans radius centers 2.011011 / 8.398631 um, midpoint 5.204821 um.
- Counts (rows KMeans smaller/larger; columns threshold capillary/noncapillary):
  `[[13414, 669], [0, 585]]`. The threshold yields 1,254 noncapillary-sized branches.
- Agreement: 95.4391% of branches and 97.3334% of total centerline length.
- Disagreement: 669 branches, 24.876213 mm; radii 3.500697 to 5.202535 um.
- The KMeans larger group covers 46.6507% of the threshold noncapillary group.
  This is agreement between size rules, not anatomical accuracy or voxel overlap.
  Ji's fluorescence radii were calibrated; this comparison transfers their cutoff
  to our EM EDT medians, not their measurement/calibration procedure.

Outputs: `<paper-root>/analysis/caliber_threshold_2026-11-07/`.
Reproduce with the project Python and `scripts/compare_caliber_threshold.py
--run <input above> --output <new directory>`; default radius cutoff is 3.5 um.
The script checks ordered labels, totals, finite measurements, and saved hashes.

Also inspected the public skeleton data underlying Javier's exported viewer state.
Separate anatomical layers are red PAs, blue AVs, purple PCVs, and a green `BBs`
surface group. The latter's pial identity is an inference from geometry and the
paper's description, not an explicit label in the export. The Morphology layer is
a separate scalar overlay, hidden in the saved state. Its v7 skeleton has 536,492
vertices and 539,688 edges, with radius, diameter, length, straightness, angle,
branch ID, and distance-from-edge attributes. Valid diameter values equal twice
radius exactly. The anatomical subset exports instead have placeholder radius=1.
This resolves the radius/diameter relation for the exported morphology values;
it does not establish equivalence of branch definitions with our reconstruction.
Downloaded files and hashes are in the paper's `javier_annotations/morphology_v7`
and `BBs_v7`; inspection JSON and anatomical-layer figures are in
`analysis/viewer_layers_2026-11-07/`. These reference images are not our predictions.

## VesselEMPy package and command — 2026-10-21

User authorized the name VesselEMPy for the repository, Python distribution,
import package and console command. Version 0.3.0 moves source to
`src/VesselEMPy`, updates analysis-script imports, the viewer subprocess,
generated Slurm commands/job names, current documentation and repository links.
Use `import VesselEMPy`, `python -m VesselEMPy`, or `VesselEMPy` with this exact
capitalization. See MIGRATION.md for existing installations.

New environments default to VesselEMPy; activation helpers recognize the existing
vessel2graph environment without relocating it. Old generated job files must be
regenerated before submission. Historical entries below, frozen manifests,
dependency snapshots and reference-directory paths retain their original names.
No datasets, accepted outputs, numerical settings or dependency pins changed.

Windows verification exposed the cluster code's unconditional use of
`os.sched_getaffinity`. Automatic worker selection now falls back to `os.cpu_count`
or one worker on platforms without that function; explicit worker settings and
Linux affinity behavior remain intact. The segment.py source change invalidates
earlier stage markers under the existing scientific code-hash check. Completed
run artifacts are preserved; no production experiment was rerun.

Validation: 47 tests pass in an isolated Windows environment, including optional
viewer tests, Slurm command parsing and the worker fallback. Editable and wheel
installations pass; the installed wheel's package version, module command and
console command report VesselEMPy 0.3.0. Bash activation passes mocked legacy,
new, both-present and missing-environment cases; PowerShell helpers parse cleanly.
No job was submitted to Misha. Its checkout needs the documented pull/reinstall.

## Why the caliber post-processing looks the way it does — 2026-10-20

Evidence behind the 2026-10-17 port, from experiments on the full mouse volume (thinning
skeleton, 2,015,805 nodes, 14,668 branches). Scratch scripts and outputs: shared storage
vessel2graph/mouse-full/ (kmeans2/, kmeans2_tree/) and ~/bloodvessel/caliber_test/.

- Trunk-angle tiers dropped. Grouping branches into trunks by continuation angle (150 and
  160 degrees) pulled many capillaries into the trunks, which defeats the purpose (user
  judgement on inspection). The apparent parallel orientation of capillary trunks is an
  anisotropy artefact: trunks run along z (0.97-0.98), the axis with 5x coarser voxels.
  The figure uses a plain two-class KMeans on per-branch median radius instead.
- Median over all branch nodes, not sphere-rule reduced nodes. The reduced set
  over-weights the thin tapering end of large dead-end stumps, which were then classed as
  capillary and dented the large vessel (user-flagged at 3877,263,270 and 4023,291,199).
  Branch medians reduced vs all nodes: 6421 2.05 vs 5.71 um, 6422 1.49 vs 6.62 um,
  4799 1.08 vs 11.09 um. Two-class centres with all nodes: 2.01 / 8.40 um.
- Ellipsoids only at mixed junctions (user design). Their job is to stop a thin side branch
  from claiming voxels inside a thick vessel's wall, together with the branch-end relabel.
  Painting 100x100 surface samples costs 20.4 min for every node, 3.4 min for the 353,959
  sphere-rule reduced nodes; flagging only the junction and larger-class nodes within 1.5
  junction radii needs about 16-18k ellipsoids.
- Euclidean, not chessboard. On a half slab chessboard CDT ran about 7.6 min against 12.5
  min for EDT, but with 1280x256x256 nm voxels it gave 74% of voxels a different nearest
  seed, and it ran out of memory at 46 GB on a 1/8 slab.
- KD-tree kept, now checked. The per-voxel tree search came from v0.2 without comparison to
  a distance transform. Against a full-volume EDT with return_indices to the same 21.1M
  seeds: 6,410 of 228,458,601 voxels differ (ties). Tree build 36 s, queries 85 s on 8
  CPUs; the EDT step alone is about 23.5 min single-threaded.
- v0.2 had also dropped the sandwich rule and replaced legacy label_branch_points with a
  largest-radius-neighbour rule; both restored to legacy behaviour.

Pipeline run (config pipeline-thinning/mouse_full_caliber.yaml, Slurm bigmem, 8 CPUs,
200 GB; output pipeline-thinning/mouse_full_caliber/): 23 min 20 s, peak RSS 120 GB.
Large class from 5.22 um; branches 14,083 / 585 after KMeans, 14,062 / 606 after 21
sandwiches; 8,909 end-relabelled nodes; 16,148 ellipsoid nodes; 19.16M seeds; dust
relabelled 128 of 140 large pieces (1.98M voxels); final voxels 173.2M / 55.2M (24.2%
large); all 228,458,601 mask voxels assigned, none outside. The scratch figure layer
(kmeans2, reduced-node median) gave 586 large branches and 24.5% large voxels.

Open: the segment stage took 1,215 s against about 2 min of queries. CPU averaged 110%, so
the time is serial work, most likely HDF5: uint32 gzip with automatic chunks (10,56,161),
written, read back for dust, rewritten, and read again for voxel counts. Not profiled. A
uint8 label volume held in memory and written once should remove most of it.

## Caliber post-processing ported for the full mouse volume — 2026-10-17

Legacy steps lost in v0.2 are back, for a two-class caliber figure on the full mouse volume
(user request). graph.py: sandwich rule (`graph.sandwich`), junction label = largest incident
class (legacy label_branch_points; was largest-radius neighbour), and `ellipsoid_seed` flags at
junctions where a smaller class meets a larger one (`graph.ellipsoid_reach`, 1.5 junction radii).
segment.py: point seeds for all other nodes, parallel KD-tree queries (`segment.workers`),
Euclidean distance by default, and top-down cc3d dust in label mode (`segment.dust_ratio`, 0.01).
Validated outside the package on the full mouse volume (scratch script kmeans_caliber.py):
the tree and a full-volume EDT to the same seeds differ in 6,410 of 228M voxels; whole script
4.8 min versus 26.7 min. The median over all branch nodes stays: a median over sphere-rule
reduced nodes classed tapering large-vessel stumps as capillary and dented them.
The thinning work was committed separately. 43 tests pass, 3 skipped.

## Loop rule gains an anatomical floor — 2026-10-13

`skeleton.thinning.min_loop_perimeter_nm` (default 70000) joins `loop_factor`; a loop is
opened when its perimeter is below the larger of the two limits. Reason: on a slice of the
BvEM human volume (label 363, x 6500-7500) the user confirmed by inspection that only the
3 loops of 435-493 um are real and the other 411 (all <= 61 um) are not, yet their
perimeter/(2*pi*max radius) reaches 7.0, while real mouse chunk 2 loops start near 5
because a trunk on a loop inflates the largest radius. No single loop_factor separates
both; the claimed "gap at 3" holds for mouse chunk 2 only. In absolute perimeter both agree:
spurious <= 61 um, real >= ~82 um (mouse 82-109 um loops not individually inspected).
Loop width over median diameter was also tried and overlaps slightly (8.6 vs 8.2).
With the floor: human slice 414 -> 3 loops; mouse chunk 2 435 -> 351 (was 352);
macaque unchanged (11 branches). 70 um is a capillary-mesh prior for cortex, not a
geometric constant: set it per tissue, 0 disables. 35 tests pass, 3 skipped.
BvEM human download and derived files: shared storage vessel2graph/bvem-human/.

## Thinning is the default skeleton method — 2026-10-12

`skeleton.method: thinning` (new default) replaces Kimimaro tracing; `method: kimimaro`
keeps the TEASAR path unchanged. Implementation: src/vessel2graph/thinning.py, using
scikit-image 0.24.0 Lee thinning (new pinned dependency) and `edt` for radii. No
caliber-dependent parameter exists. Settings under `skeleton.thinning`:
`closing_radius_nm` (0), `fill_holes` (true), `prune_factor` (1.5), `loop_factor` (3.0).

Rules, all relative to local vessel size:
- Stub pruning: a dead-end branch is removed when shorter than prune_factor x the LONG
  half-width of the vessel cross-section beside its junction (32 transverse diameters by
  ray casting, measured 1.5-3 junction radii away), plus one voxel diagonal. The inscribed
  radius is the short half-width and needed a factor of 3 on flattened macaque sections.
- Loop opening: a loop with perimeter below loop_factor x 2*pi x its largest node radius
  cannot encircle a gap in its own vessel; its narrowest stretch between junctions is
  deleted. On mouse chunk 2 loops separate cleanly: 173 below a ratio of 3, none from 3-5.
- Tips within two voxels of a full-volume face are vessels leaving the volume and are
  never pruned. Each face cross-section is pinned by a one-voxel whisker in padding,
  because Lee thinning recedes from even-width free ends (a straight even-width bar
  vanishes entirely). Interior dead ends can still recede; `components_without_skeleton`
  in skeleton-thinning.json counts objects erased outright.

Results through the unchanged graph/segment/report stages (pipeline-thinning/ on shared
storage). Macaque label 1, closing 1024 nm, spacing as configured (320,256,256): 11 branches,
7 endpoints, 5 junctions, one component, 1563.1 um, matching the accepted Kimimaro topology
(11/7/5/1, 1611.5 um); skeleton stage 84 s of which closing 56 s, peak RSS 4.4 GiB.
Mouse chunk 2 (212x950x700, labels 1-3, closing 512 nm): one component, 352 loops kept of
435, 393 protected face tips, 560 endpoints, 2170 branches; skeleton stage 19 s, peak RSS
1.8 GiB. Kimimaro on the same chunk: 587 s (const 5000) to 6 h 38 min (const 256), zero
loops by construction. All mask voxels assigned in both runs. 34 tests pass, 3 skipped.

Not established: accuracy against an independent reference; centring in thick vessels
under 5:1 anisotropy; behaviour above ~0.6 billion voxels (graph clean-up uses NetworkX
node objects and will need an array rewrite for the 11.5-billion-voxel mouse volume).
pipeline.py changed and thinning.py joined SCIENTIFIC_MODULES: earlier stage markers are stale.

Open data question: the public BvEM release (s3://bossdb-open-data/wei2024) lists the
macaque volume at 176x176x240 nm (XYZ) with this file's exact shape, against the
(320,256,256) ZYX recorded here as user-confirmed. Lengths and radii scale with it;
topology does not. Unresolved; configs unchanged.

## Slurm large-memory submission — 2026-10-11

Added `--slurm` (write script) and `--submit` (write and sbatch) to every compute
command, a validated `hpc:` config section (default partition bigmem), and
src/vessel2graph/hpc.py. Scripts and logs go to `<output.directory>/slurm/`; jobs run
under `/usr/bin/time -v` for measured peak RSS. check_memory now bounds available
memory by the Slurm job allocation (SLURM_MEM_PER_NODE / PER_CPU) when present.
segment.py changed, so scientific_code_digest changed: stage markers written before
this date are stale. 29 tests pass, 3 viewer tests skipped. No job was submitted and
no real-data stage has run. See CLUSTER_HANDOFF.md, "Large-memory Slurm jobs".

## Misha core environment verified — 2026-10-09

Loaded the site `miniconda` module (Conda 24.3.0) and created the workspace environment
at `.tools/conda-envs/vessel2graph`, Python 3.11.17. Conda/pip download caches are inside
`.tools`. Installed the package editable with its test extra and requirements-core.txt
constraints, preserving every core pin, including Kimimaro 4.1.2 and cloud-volume 10.4.0.
Existing user environments and shell profiles were not modified. Activate from the
repository root with `source scripts/activate.sh`, or `module load miniconda` and
`conda activate "$PWD/.tools/conda-envs/vessel2graph"`.

Verification: pip check clean, core imports pass, synthetic Kimimaro tube produces
34 vertices / 33 edges; pytest reports 28 passed, 3 skipped (optional Neuroglancer
viewer is not installed). The Windows-era interrupt test replaced every time.sleep
call, also interrupting POSIX subprocess.wait during cleanup; it now restores the
real sleep before raising one simulated Ctrl+C. No production/scientific code changed.
Reports: `outputs/misha-environment-check-2026-10-09.json` and
`outputs/misha-pytest-2026-10-09.xml`. Observed Linux dependency snapshots:
`locks/requirements-linux-py311.txt` (excludes editable project entry) and
`locks/conda-linux-64.txt` (explicit Conda packages). Windows snapshots remain intact.
Full-volume mouse estimation/tracing and optional viewer validation are still pending.

## Misha migration inspection — 2026-10-09

Source checkout is now on Yale Misha at commit `1904416`. The Windows environment
described below is historical; this checkout has no workspace environment or
`configs/default.local.yaml`. Site Miniconda modules are available. The existing
user `yf354` environment supplied h5py for read-only input inspection only; it has
not been validated as the project runtime. Linux installation/tests remain pending.
All 17 accepted artifacts listed in PHASE2_ACCEPTED_MANIFEST.json are absent from
this checkout and require separate transfer if needed for evaluation.

User identified `mouse_microns-phase2_256-1280nm_bv_gt_crop_v4.h5` in their sibling
`bloodvessel` directory as the target. A complete bounded-slab inspection confirms
dataset `main`, shape ZYX (624,3570,5144), uint8, gzip, labels 0 and 1 only:
234,974,095 foreground voxels and 11,224,211,825 background voxels. Select label 1.
Use previously confirmed mouse spacing (1280,256,256) nm; the file has no dataset
attributes supplying spacing. File size is 47,089,102 bytes, but the uncompressed
array is 11,459,185,920 bytes (10.67 GiB). Foreground bounds, half-open ZYX, are
[(0,624),(43,3570),(0,5144)]; a one-voxel halo crop is (624,3528,5144).
Inspection report and exact local input path: ignored
`outputs/misha-input-inspection-2026-10-09.json`. Original data were opened read-only.

Current development allocation: Slurm job 2769044, partition devel, account kuan,
8 CPUs, 64 GiB, five-hour time limit. The current code's additional-memory preflight
is 128.07 GiB for estimation and 253.12 GiB for cropped tracing (256.13 GiB uncropped),
before process RSS/reserve. These are heuristics, not measured peaks; the current
allocation is inadequate for the full volume. Host-wide free memory must not be
treated as the job allowance: check_memory currently reads psutil host availability
and the configured process budget, without automatically reading Slurm/cgroup limits.
Next: isolated Linux setup and synthetic tests, representative-crop validation, then
a separately sized full-volume allocation with explicit resource budgets. No estimator
changes, preprocessing, skeletonization, job submission or publication occurred.

## Phase 2 begun — 2026-09-10

Publication authorized by owner: preserve the previous public version with the tag
legacy-before-v0.2.0 and update public main directly. Prepared using a clean clone of
public commit fbaa80e1437aaeb6b5e30d99a5ef13f6aad5c9b9, with sanitized current files
and no imported workstation history. MIGRATION.md documents replacement of src/main.py
and requirements.txt by the installed package/configuration workflow. Legacy images stay.

Showcase restoration: user wants the original project's philosophy and operation figures
preserved. README now leads with graph-based vascular analysis, three segmentation modes,
and experimental binary-only TEASAR estimation with a workflow diagram; operational
instructions remain in README and docs/QUICKSTART.md. Four original PNGs downloaded
unchanged from public commit fbaa80e1437aaeb6b5e30d99a5ef13f6aad5c9b9 and inspected.
images/README.md records provenance/hashes. Original runtime claims and automatic joining
are not presented as current behavior; original images are labeled as showcase examples.
Recommendation: retain existing public Vessel2Graph repo, preserve/tag legacy history,
apply sanitized snapshot on a branch/PR without importing local private Git history.
No publishing, remote setup, tag or branch action performed.

Public-path cleanup: machine-specific absolute paths removed from publication configs,
notes, historical metadata and helper scripts. Portable data examples use ../data/;
project artifacts use relative runs/outputs paths. Historical source-audit and baseline
recording scripts now require explicit --source / --input arguments. Absolute working
configs remain in ignored configs/*.local.yaml; default.local.yaml keeps the active viewer.
Pre-cleanup source backup: outputs/pre-publication-path-cleanup.zip (ignored).
The previous Git commit still contains old paths: use the sanitized source snapshot
for a fresh public repository, or explicitly review/sanitize history before publishing it.
Do not push existing history merely because current files pass the path scan.

GitHub preparation checkpoint: user requests wrapping up local work; mixed-caliber
experiments are reserved for Misha. Version 0.2.0 packages the current experimental
binary-only estimator. README and CLUSTER_HANDOFF.md describe setup, accepted result,
full-volume memory limits, and pending Linux/mixed-caliber validation. Direct estimator
dependencies edt/cc3d/fill-voids are now explicit; no environment dependencies upgraded.
Root config selects ignored configs/default.local.yaml, preserving the current branch
comparison locally. Fresh users copy configs/example.yaml to that path and edit it.
PHASE2_ACCEPTED_MANIFEST.json freezes hashes of accepted artifacts (data stays outside Git).
31 tests pass, pip check clean, environment synthetic tube 34 vertices/33 edges passes.
Source and wheel prepared under ignored dist/. No remote configured, no commit/push or
publication performed. Historical research notes/configs retain workstation paths;
portable usage starts from configs/example.yaml. Windows locks remain historical.

VISUAL ACCEPTANCE — user inspected the old/new branch overlays and the closed mask and
reports the 1024 nm closing result is a perfect skeleton from every observable side.
Accepted run: runs/macaque-closing-1024nm-volume-estimated-v2; its prepared mask and
measurement-derived parameters are under runs/macaque-closing-1024nm/estimation-volume-v2.
Preserve this run as the visually accepted phase-2 development reference; do not overwrite.
User explains old branch 8 occupied a thick junction region. The new skeleton correctly
repartitions that region among three adjoining branches and extends the other two
topological neighbors. Therefore absence of an exact old 8+13 merged path is NOT a
failure: deleting 12 and merging 8/13 was an incomplete expectation. Earlier geometric
comparison cautions remain historical, superseded locally by this visual assessment.
User also confirms the visible gap is gone in the closed mask: it was a narrow, sharp
local surface indentation/open cleft, rather than an enclosed cavity. Closing smooths
that defect. Their local-convexity description is observational, not a universal vessel
constraint or an implemented convexification rule. Do not enforce convexity at real
branch junctions or infer global biological accuracy from this one inspected volume.
All four TEASAR settings were derived from binary measurements. The 1024 nm preparation
radius was explicitly selected during development, not automatically estimated yet.

Viewer correction: user wants original branch colors and independently selectable branch
IDs, not solid recoloring. Root comparison config now has only OLD - by branch (hole
filled), IDs 1–13, and NEW - by branch (4 voxel closing), IDs 1–11, plus hidden current
input mask. visualization.skeleton_overlays supports mode: branch, loading each run's
branches.json and preserving the existing branch-color function. The old run is the
hole-filled-only candidate where user identified 8/12/13, not the later 320 nm closing.
Viewer layer state and all per-branch geometries verified; no science rerun.

User visually reports the 1024 nm closing skeleton looks perfect and requested overlays
to inspect changes. Root config now selects configs/macaque-skeleton-comparison.yaml:
old hole-filled candidate orange + current 1024 nm cyan visible, intermediate 320 nm
purple hidden. Current branch-colored skeleton and prepared mask are available hidden.
Viewer supports explicit visualization.skeleton_overlays (name/path/color/visible),
using saved physical coordinates with no retracing. Source geometry checked:
old 4587/4586 vertices/edges, current 4551/4550, intermediate 4583/4582.

Latest closing trial: user requested radius 3–5 voxels; used 1024 nm physical radius
(4 XY voxels, 3.2 Z voxels), footprint 207 voxels in 7x9x9 bounding box. Raw label 1
was closed, then enclosed-filled: +147,128 voxels (3.618%), zero removed, zero further
fill additions, one component preserved. THE CLOSED MASK IS BOTH THE ESTIMATION AND
TRACING INPUT, as user emphasized. Original input and all previous trials preserved.
configs/macaque-closing-1024nm.yaml produces 381 profiles: scale 2.7668182781209683,
const 9649.594701928663 nm, exponent 8, amplitude 16384. Estimation 95.257 s;
tracing 23.205 s, sampled peak RSS 10.322 GiB, minimum available 7.180 GiB.
New run runs/macaque-closing-1024nm-volume-estimated-v2: 4551 vertices, 4550 edges,
11 branches, 7 endpoints, 5 junctions, one component, 1611.473 um total length.
No branches below 10 um, no endpoint within 15 um of the user-identified old junction.
Old branch 13 maps closely to new branch 11 (98.23% within 1 um, p95 832 nm), but
old branch 8 has shifted substantially (only 26.67% within 1 um of new branch 11).
Do not claim exact reunion of old 8/13 or globally improved accuracy. Baseline proximity
within 1 um is 80.69%; baseline is imperfect and this is not an accuracy percentage.
All vertices inside prepared mask, maximum edge 483.189 nm. Frozen baseline hashes
verified by evaluation script. Root config now selects this 1024 nm trial for review.
No estimator formula or dependencies changed; closing radius remains user-directed.

Closing experiment (2026-09-10): user identifies branches 8 and 12 of the binary-only
candidate as artifacts; branch 12 is a 5.118 um spur whose junction divides 8 and 13.
These IDs belong to runs/macaque-volume-estimated-v2, not the frozen baseline.
User authorized small binary closing because defects connect to exterior background.
Added explicit estimate --closing-radius-nm, physical ball, zero padding before closing
and cropping afterward, with foreground preservation and component-count rejection.
320 nm trial from original label 1: closing adds 90,275 voxels, filling adds 3,755;
total +94,030 (2.312%); original/prepared components both 1. 322 profiles derive
scale=2.7660304136746587, const=9380.794701928668 nm, exponent=8, amplitude=16384.
Estimation took 42.335 s. Input config configs/macaque-closing-320nm.yaml;
candidate runs/macaque-closing-320nm/estimation-volume-v2/candidate.yaml.
Tracing completed after adding opt-in skeleton.crop_empty_border (zero halo retained,
physical coordinates restored). Candidate enables it; original inputs remain full-sized.
Empty-background crop reduces (450,1271,995) to (447,1219,746), offset ZYX (2,22,90).
Uncropped live trial stopped at 11.228 GiB RSS as free memory crossed the 2 GiB reserve;
saved at outputs/closing-320nm-uncropped-memory-monitor.json. Cropped trial passes normal
preflight, finishes tracing in 25.146 s, sampled peak RSS 10.320 GiB, minimum free 2.760 GiB.
scripts/run_monitored_skeleton.py now retains normal preflight and adds live limits.
New skeleton: runs/macaque-closing-320nm-volume-estimated-v2, 4583 vertices/4582 edges,
one component, 13 branches, 8 endpoints, 6 junctions. All vertices inside prepared mask;
all edges local. Nearest junction moved 9.836 um from the user-identified old junction;
a 5.076 um spur remains and old 8/13 are not reunited as one branch. This is not a
confirmed improvement. Baseline vertex proximity within 1 um falls from 95.40% to 86.88%;
proximity is not accuracy. Root viewer config now selects closing trial for user review;
previous candidate and frozen baseline preserved. See closing-evaluation.json and
baseline-evaluation.json in the new run. Pipeline code change invalidates old cache
fingerprints if computation is requested; do not recompute frozen baseline artifacts.
31 tests pass, including identical cropped/uncropped synthetic Kimimaro vertices/edges/radii
with and without boundary-touching vessels, closing exterior channels, crop-edge preservation, and rejection
of inter-component merging. Component counts cannot rule out new connections within one
component; local visual evaluation is still required. Closing remains opt-in, not an
automatically estimated preprocessing setting. scripts/evaluate_closing_candidate.py
compares the user-identified old branches geometrically after tracing becomes possible.

Previous viewer selection (superseded by the closing trial above): root config.yaml pointed
to runs/macaque/estimation-volume-v2/candidate.yaml, whose output directory is
runs/macaque-volume-estimated-v2. `vessel2graph view --config config.yaml` displays its saved
branch skeleton; input_mask is the explicitly hole-filled mask and initially hidden. Original
phase-1 config remains configs/macaque.yaml. No scientific stage rerun for this switch.

Latest user interpretation: the shortest baseline branch was an artifact. Saved graph confirms
branch 12 is shortest (11.712 um) and an isolated 31-vertex component. Its absence in the binary-only
candidate is therefore an improvement under the user's identification, not a missing-arm target;
do not optimize to restore it. Another isolated baseline piece is branch 13 (72.640 um, 168 vertices),
which the candidate follows and connects into the main skeleton rather than removing. It is not
the second-shortest branch by length (branch 3, 28.813 um, in main component). The user's second
reported unrelated-component artifact is not yet unambiguously identified. Label 2 is excluded
in both runs. See PHASE2_BINARY_ONLY.md for corrected interpretation; no parameters changed.

LATEST USER CORRECTION: useful parameters must be derived from binary input + spacing only.
An accepted skeleton is evaluation only. The previous reference-calibrated experiment does
NOT satisfy that goal; prior claims of meeting the user's target through it were overstated.
User also reports holes and explicitly permits investigating/using filling/binary extension.

Current binary-only result: docs/PHASE2_BINARY_ONLY.md. Implemented volume_estimation.py and
made it the default estimate method; --fill-holes explicitly prepares a separate mask. Macaque
enclosed filling adds 39,112 voxels, preserving one input CC; EDT max increases to 4890.873 nm.
303 physical profiles derive scale=2.959324, const=9137.594702 nm, pdrf_exponent=8, pdrf_scale=16384.
No reference graph, learned coefficient, or prior values of these four parameters are used.
Soma handling disabled, max_paths=None, dust=0. Full final-code blind replay with a nonexistent
skeleton and all four incoming parameters set to 999999 reproduces the identical proposal,
centering survey and prepared-mask hash. Evidence: outputs/binary-estimation-v2/blind-replay-verification.json.

Fresh binary-only candidate (runs/macaque-volume-estimated-v2): 4587 vertices, 4586 edges,
13 branches, 8 endpoints, 6 junctions, 1 component, 1632.153 um length; zero branches below 5 um.
95.40% of baseline vertices within 1 um; all new vertices inside prepared mask; all edges local
voxel steps. Skeleton 26.09 s; initial estimate 35.12 s, final-code replay 35.36 s. Peak RSS not
measured; 16 GiB budget/2 GiB reserve used. This is promising, not independent accuracy validation.

One ablation removes only the transverse-radius tip floor: 689 branches, 626 below 5 um,
169.59 s skeletonization. It is not preferred. Short reference branch 12 has the same 9.820 um
max discrepancy in both candidates, so the added floor alone does not explain it. Do not claim
all reference arms recovered. Overlay: outputs/binary-estimation-v2/comparison.png. Both runs
contain baseline-evaluation.json; scripts/evaluate_volume_candidate.py reproduces evaluation.
27 tests pass. New clean input config: configs/macaque-binary.yaml. Existing candidate viewer:
python -m vessel2graph view --config runs/macaque/estimation-volume-v2/candidate.yaml.
Original inputs/baseline preserved; no joining, pruning, publishing or dependency changes.
Next: inspect local discrepancy in 3D and evaluate the fixed rule on independent geometry.

Historical result (not the current goal): first reference-calibrated exclusion estimate reproduces the accepted macaque
graph BYTE FOR BYTE in a fresh skeletonization (source=null). Same 4520 vertices, 4517 edges,
13 branches, 11 endpoints, 5 junctions, 3 components and radii; zero added short branches.
This was same-dataset reference calibration, not successful binary-only estimation or transfer
validation. Details: docs/PHASE2_REFERENCE_CALIBRATION.md. Candidate directory:
runs/macaque-reference-calibrated-v1; comparison and estimator-link JSON record verification.

Packaged calibrate command learns alpha=2.477951598993 from maximum foreground distance minus
1.5*nearest-reference radius, divided by input EDT maximum. estimate --calibration applies
const=alpha*EDT_max + half voxel diagonal using only the input segmentation and model. On macaque,
const=11178.481761 nm versus hardcoded 30000; scale=1.5 and all other TEASAR settings held fixed.
Model: calibrations/macaque-reference-v1.json, with fixed context guards and training provenance.
No independent centering/scale estimator implemented in this step; legacy soma/path-cap settings
remain explicit. Commands without --calibration retain the earlier experimental heuristic.

Fresh skeleton stage 37.14 s, graph ~0.14 s. Packaged calibration 11.28 s, reference-free
estimation 8.15 s. Generated config exactly matches tested config. Conservative preflight used,
no peak RSS measured; actual resource config uses 16 GiB with 2 GiB reserve. 23 tests pass,
including application without an accessible reference graph and physical exclusion scaling.
Frozen baseline skeleton/graph/branches/metrics hashes verified. No dense run, pruning, joining,
second candidate, publication or dependency change. Next assess a frozen model on independent
geometry; do not confuse this exact training reproduction with a general estimator guarantee.

Latest source investigation: docs/PHASE2_RADIUS_SOURCE_AUDIT.md records the original radius,
class-dusting and shell-recovery workflow, installed Kimimaro Python execution, and controlled
probes. Original scripts/statistics snapshotted with hashes under reference/; originals unchanged.
One CPU EDT of saved mouse chunk (212,950,700), spacing (1280,256,256), exactly reproduces all
raw GMM class voxels using saved thresholds. Corrected Gaussian boundaries are 1929.638 and
3860.153 nm (73,015 raw class assignments change); no saved volume overwritten. Chunk input and
all three class stages share 3,585,679 foreground voxels. Parent crop coordinates remain unknown.
The large mouse input was inspected by metadata only. The original script deliberately executes
vol>0 despite unused mask_value=1; preserve all nonzero chunk labels for reproduction, while
macaque remains explicit label 1.

Known-radius probes expose an estimator assumption: forcing three GMMs onto a single 1536 nm
radius tube's erosion curve gives means 481/913/1337 nm, not three vessel populations. Keep this
workflow as experimental caliber evidence, supplement with ridge/core radius measurements, and
calibrate the interpretation. Actual float32 PDRF probes confirm exponent alone can improve ratios
while collapsing absolute thick-vessel penalties; next initialization should assess exponent and
amplitude jointly. Installed invalidation rejects array-valued scale. A spatial PDRF/exclusion
adapter needs explicit integration, not hard class splitting or global monkeypatching.

Recovered earlier iterative proposal from Downloads/caliber_skeletonization.md: scale/exponent
grid scored by topology, coverage and parsimony. This was missing from project-note detail;
source audit records it and its limitations. No new skeleton run was needed for these checks;
reruns remain authorized for informed estimator candidates. Scripts audit_radius_estimator.py
and probe_caliber_initialization.py completed; JSON/provenance in outputs/radius-estimator-audit.

Latest user direction: further skeletonization runs are authorized for developing a good automated
TEASAR estimator. The no-rerun restriction was specific to the completed graph diagnostic.
Mathematical initialization plus purposeful iterative calibration is in scope; approximately one
production skeletonization remains an efficiency aim, not a one-experiment development limit.
Existing notes contain centering/exclusion formulas and calibration strategy, but no implemented
adaptive parameter-update/stopping loop. A newly documented proposed iteration outline is in
PHASE2_PARAMETER_ESTIMATION.md. Prioritize estimator development over further descriptive graph
analysis unless a diagnostic directly informs a parameter decision.

Latest completed diagnostic: exact saved-graph branch lineage confirms 12 new interior junctions
split 8/13 original branches into 25 backbone descendants; 143 candidate branches are entirely
added, with no mixed branches. Of 76 new junctions, 64 are off the backbone. All 11 original
endpoints remain degree 1. Branch 1 splits at 72.21% and 90.88% toward its original endpoint,
leaving a 7.403 um terminal piece. Only 1/8 splitting junctions on original terminal branches
lies within the terminal-most 20% of its branch length; no general terminal concentration is
demonstrated. Backbone descendant minimum/median length is 7.403/39.287 um. See
docs/PHASE2_BRANCH_SUBDIVISION.md for all 13 lineages, exposure-adjusted counts, and limitations.
Script: scripts/analyze_branch_subdivision.py; JSON and three CSVs saved in the candidate run.
Frozen baseline graph/branch hashes verified; no skeletonization, dense computation, pruning,
or parameter change. 20 tests pass (two existing Neuroglancer warnings).

User reaffirmed that phase 2's main purpose is automated TEASAR parameter estimation integrated
into the packaged pipeline. This diagnostic informs that estimator, not a new cleanup stage.
Saved sample radii imply baseline exclusion 31.884–36.621 um versus candidate 4.906–16.634 um,
despite the larger scale. Next inspect sampling/axis reliability and residual-path suppression
with inexpensive controlled geometry before proposing another full-volume candidate. Current
rule remains experimental, not accepted as an automatic default. Phase 1 is closed; phase 2
remains unvalidated and uncommitted.

User inspected the candidate: majority of skeleton looks fine, with many tiny branches clustered
around terminal regions. Saved-skeleton analysis (scripts/analyze_terminal_branches.py) confirms
all 4,517 baseline edges are preserved exactly; 705 additional edges form 12 connected offshoot
trees, each attached at one baseline vertex. Added length is 299.37 um. Candidate median branch
length is 1.376 um versus baseline 82.620 um. 129/168 branches are below 5 um, all entirely added;
their median nearest other short-branch center distance is 0.656 um (90th percentile 1.335 um).
101 branches are below 2 um. Length thresholds are descriptive, not validated pruning rules.
Do not conflate terminal offshoot trees with proximity to original baseline endpoints: only 2/12
attachment sites are within 30 um along the baseline of an original endpoint; median distance
is 127.96 um. Original backbone preservation supports a localized offshoot failure interpretation,
not globally disrupted tracing, but baseline itself is not ground truth. No pruning or new
skeletonization performed. JSON and branch CSV are in runs/macaque-estimated-v1.

User authorized parameter generation after accepting checkpoint 9dddef5. Added experimental
estimate command, measurement report/sample artifact, candidate YAML and three estimation tests.
17 tests pass. No full-volume parameter sweep or new dependencies. Macaque measurement completed
in 21.49 s, ~3.87 GiB sampled peak RSS; proposal scale=3.713996, const=241.594702 nm, 227 sampled
cross-sections. Centering/soma/path caps held fixed. See PHASE2_PARAMETER_ESTIMATION.md for
assumptions and sampling limitations. Candidate config: runs/macaque/estimation/candidate.yaml;
candidate output: runs/macaque-estimated-v1. Phase-1 artifacts were not overwritten.
After two preflight refusals, the user freed memory to 17.14 GiB available. The single candidate
skeletonization completed in 74.02 s, followed by graph extraction in 0.16 s. Candidate: 5,225
vertices, 5,222 edges, 3 components, 90 endpoints, 81 junctions, 168 branches, 1,909,099.33 nm length.
Baseline: 4,520 vertices, 13 branches, 3 components, 1,609,731.78 nm length. All baseline vertex
positions occur in the candidate; the three frozen component-pair inspection sites remain
disconnected. Extra tracing is not proof of recovered anatomy and may be spurious branching.
scripts/compare_candidate.py wrote runs/macaque-estimated-v1/baseline-comparison.json.
No dense candidate segmentation was generated. Inspect the saved candidate in Neuroglancer;
do not accept this heuristic or launch additional full-volume candidates without a specific rationale.

## Phase-1 checkpoint — 2026-09-10

User accepted phase 1, including visualization, and authorized a local Git checkpoint only.
Final checks: 14 pytest tests pass; pip check passes. Neuroglancer emits two upstream tostring
deprecation warnings in the test suite, without failures. Scientific fingerprints now exclude
viewer/CLI/config source; effective scientific values remain fingerprinted. Old stage markers
are stale under the new format; accepted outputs are preserved and were not recomputed/restamped.
docs/PHASE1_BASELINE.json records artifact/input hashes, five junction sites, the smallest-median
branch midpoint and candidate inter-component endpoint pairs. These sites are inspection aids,
not confirmed ground truth. docs/PHASE2_EVALUATION.md defines the first comparison procedure.
Generated outputs, runs, reference copies and environments are excluded from Git. This checkpoint
does not back up data volumes. No GitHub push or phase-2 computation is authorized by this step.

## Update — 2026-09-10: radius zoom artifact

Radius image averaging mixed positive radii with zero background at coarse scales, causing
false small-radius borders. Disabled radius LocalVolume downsampling (None, maximum factor 1)
for quantitative inspection. Image remains scalar float32; saved data are unchanged. Full-resolution
viewing costs more chunk traffic at wide zoom. Radius 3D surface mesh is still not implemented;
the existing image layer displays slices, including planes in the 3D panel.

## Update — 2026-09-10: viewer shutdown

Viewer CLI now supervises an isolated child process. Parent polls with short interruptible
waits; Ctrl+C terminates only the read-only viewer worker, with a bounded kill fallback.
This avoids indefinite Event.wait on Windows and waiting on native/executor mesh work at exit.
Thirteen tests pass, including interrupt handling with a real long-lived worker process.
Existing running viewers must be restarted to use the new supervisor; scientific files unchanged.

## Update — 2026-09-10: dense radius visualization

Generated runs/macaque-radius/segmentation.h5 (float32 nm), using the existing legacy skeleton
and fixed parameters, with no new Kimimaro pass. Repro config: configs/macaque-radius.yaml.
Dense stage 42.46 s; report 16.81 s. Added radius_volume ImageLayer with continuous shader,
transparent zero background and adjustable maxRadius. Main macaque config includes it initially
hidden and preserves branch/caliber outputs. Twelve tests pass. Browser verified radius-colored
slice rendering. This is a scalar image view, not a per-radius segmentation mesh.

## Current outcome

Miniconda and the isolated `vessel2graph` environment are installed and verified natively on Windows.
No global PATH changes or standalone Python updates were made. Phase 1 package is installed
editable and has completed a full macaque run; phase 2 is now experimental (see latest entry above).

Latest implementation: src/vessel2graph, pyproject.toml, config.yaml and configs/macaque.yaml.
CLI: vessel2graph run --config config.yaml. Documentation: docs/PIPELINE.md.
Eight pytest tests pass. Saved skeleton reused unchanged (4,520 vertices / 4,517 edges),
3 components preserved, 13 branches. runs/macaque/segmentation.h5 contains uint32 branch IDs
for all 4,066,930 selected voxels, with zero nonzero voxels outside label 1.
Dense stage completed in 41.57 s; read-back report in 16.82 s. No peak RSS was measured.
Isolated loops are reported separately and excluded from ordinary branches per user direction.
Baseline limitations and differences from legacy are documented; biological accuracy and
Misha execution remain unvalidated. No automated TEASAR parameter tuning has been added.

Latest user-directed update: junctions have no branch-ID seed (branch=0); caliber seed labels
are stored separately as segmentation_label. Multiclass branch-end correction is enabled by
graph.correct_branch_ends, with snapshot-based decisions and per-node audit. It does not change
branch paths/statistics or original caliber labels. Whole-branch overrides remain omitted.
Macaque graph reports 48 corrected end nodes and 5 separately labeled junctions.
Both updated full runs completed: runs/macaque/segmentation.h5 (branch) and
runs/macaque-caliber/segmentation.h5 (caliber). Each assigns all 4,066,930 selected voxels
and has zero nonzero output outside label 1. Dense stages took ~42 s each, reports ~17 s.
The caliber run's resolved-config.yaml can be passed directly to the CLI to reproduce it.
See docs/PIPELINE.md for exact semantics.

Neuroglancer viewer is implemented: `vessel2graph view --config config.yaml`. Optional dependency
neuroglancer==2.41.2 is installed locally, core pins preserved; pip check passes. Configuration
selects layers, initial visibility and explicit branch/caliber HDF5 paths. Read-only HDF5 sources,
selected-label mask, deterministic skeleton/volume colors, physical ZYX coordinates, and diagnostic
annotations are implemented. No scientific stages run from view. Ten tests pass, including viewer
state/selection and incompatible-volume rejection. Browser verification on macaque confirmed
rendered slices/3D content, branch and caliber skeleton overlays, and corrected-node markers.
Instructions and mesh memory limitations: docs/VISUALIZATION.md. Statistical plots remain deferred.

Viewer mesh fix: h5py Dataset and SelectedMask lacked transpose(), required by Neuroglancer's
3D mesh generator. VolumeArray now serves slices lazily and materializes an array in slabs only
when meshing, with a memory preflight. Added an actual mesh-generation regression test; 11 tests
pass. Full macaque mask, branch and caliber mesh generation and all four skeleton encoders were
verified. Browser verification separately showed the caliber surface without skeleton overlays
and the radius skeleton alone. Earlier browser smoke checks had not established mesh success.
Restart an existing viewer process to load this fix; rerunning segmentation is unnecessary.

Further user-reported viewer failure: PolyMeshT complex-vertex warnings followed by process exit.
Exact native termination cause is unconfirmed; do not label it OOM or input corruption.
Viewer now disables native mesh simplification (max_quadrics_error=-1), serializes native mesh
requests globally, and resets failed generator initialization state. Input opacity raised from
0.25 to 0.5. Faulthandler enabled for future native-crash diagnostics. Eleven tests pass, including
concurrent mesh requests and slice access after meshing. Full macaque stress test requested all
16 objects with four callers (1 mask, 13 branches, 2 calibers): all returned mesh bytes, no
PolyMesh messages or exit. Browser confirmed input mask in all three slice panels and 3D.
Compared Downloads/neuroglancer_script.py: it loads a single NumPy array eagerly, transposes
ZYX to XYZ, uses [1,1,1] nm rather than actual spacing, and does not preselect all mesh objects.
The package's multi-source/preselected workload is therefore not an equivalent speed benchmark.

## Installed environment

- Manager: `.tools/miniconda3`, conda 26.7.1.
- Environment: `.tools/miniconda3/envs/vessel2graph`, Python 3.11.16 from conda-forge.
- Installer: Miniconda3-py311_26.7.1-1-Windows-x86_64.exe, official repo.anaconda.com download.
- Verified SHA256: `9022c76c3907b19131107c76c2beaae04e737d1c4c260e50b9398b655bfd28c5`.
- User explicitly authorized Miniconda after declining the earlier micromamba proposal.
- Core pins in requirements-core.txt. Exact installed snapshot in locks/requirements-win-py311.txt;
  base Conda environment reconstruction in locks/conda-win-64.txt. Windows-specific locks.
- Activate with `. .\scripts\activate.ps1`; no permanent shell hook was installed.

## Verification

- Conda and Python version commands pass; activation selects the intended environment.
- All core library imports pass; `python -m pip check` reports no broken requirements.
- Tiny synthetic tube: Kimimaro 4.1.2 produces 34 vertices / 33 edges.
- Initial test with automatically resolved cloud-volume 12.14.4 failed in skeleton merging through
  osteoid (uint32/int64 casting). Pinning upstream cloud-volume 10.4.0 resolved it. Preserve that pin.
- `outputs/environment-check.json` records the runtime, package versions and HDF5 metadata.
- `outputs/macaque-input-summary.json` records bounded-memory input label counts.
- Real-data legacy baseline now run; see the section below. No accuracy benchmark or phase-2
  computation has run.

## Macaque input

`data\macaque_mpi_176-240nm_bv_gt_cc.h5`

- HDF5 dataset `main`: shape (450,1271,995) ZYX, uint8, gzip.
- Uncompressed: 569,090,250 bytes (~543 MiB), despite a ~1.6 MB compressed file.
- Label counts: 0=564,860,982; 1=4,066,930; 2=162,338.
- Confirmed spacing (320,256,256) nm ZYX.
- User confirmed label 1 is correct. Label 2 is a mistakenly included portion of an unrelated
  object; exclude it. The pipeline input contract applies after explicit label selection.

## Device / other installations

Ryzen 7 7800X3D, 8 cores / 16 threads, ~31.1 GiB usable RAM, RTX 5070 Ti with 16,303 MiB VRAM,
NVIDIA driver 591.86. Available disk space was sufficient at inventory. WSL absent and not needed for this setup.
Standalone Python 3.10.6, 3.11.9, 3.14.3 exist under AppData/Local/Python and were left unchanged.
The old the legacy Windows py launcher launcher does not detect them; absence from PATH was not absence from disk.

## Original setup checklist (superseded by implementation above)

1. Bring in the reviewed Vessel2Graph source with upstream provenance; current root Git repo is empty
   of commits/remotes. Do not accidentally overwrite upstream or publish work.
2. Implement phase 1 per PROJECT_CONTEXT.md: config, headless CLI, IO, skeleton artifacts,
   graph/branch fixes, explicit assignment baseline, provenance and meaningful tests.
3. Estimate memory before full macaque skeletonization. Test slab/ROI only when needed and record
   changed context. A large fraction of cost follows array size, not compressed size or foreground alone.
4. Run a reproducible macaque baseline selecting label 1, recording configuration and results.
5. Misha integration later: Linux environment lock, resource configuration, no cluster changes yet.

## Legacy real-data baseline (latest)

User requested testing the existing code before packaging. Local source snapshot is at
reference/Vessel2Graph/src, copied unchanged from the previously reviewed upstream commit.
scripts/run_legacy_baseline.py runs an AST-adapted main for local paths, no GUI, cluster count 2,
new skeleton generation and dense segmentation. Source functions/TEASAR settings are unchanged.
Additional baseline imports are in requirements-baseline.txt (matplotlib and headless OpenCV);
the exact pip lock has been refreshed and pip check passes.

Full macaque label-1 skeletonization completed in 31.92 s: 4,520 vertices / 4,517 edges. Raw graph
had three components; original joining creates one. Branch extraction reports 11 branches.
Skeleton NPZ, skeleton HDF5, branches PKL and stats NPZ were saved and read back successfully.
38 skeleton points lie outside the selected original mask; cause is not yet established.

Dense segmentation stopped in the memory guard at ~13.84 GiB process RSS, after 51.47 seconds
total. No dense instance volume exists. Do not report the entire pipeline as completed, or claim
an OOM occurred; the conservative guard proactively stopped it. Saved artifacts are intact.
Detailed report and preview: outputs/macaque-legacy-baseline/README.md and skeleton-preview.png.
Next real-data work should reuse the saved skeleton, not repeat skeletonization unnecessarily.
