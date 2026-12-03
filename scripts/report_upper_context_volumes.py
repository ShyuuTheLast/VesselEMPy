"""Summarize completed upper-context exports, with matched volume views."""
import argparse
import json
from pathlib import Path
import shutil
import statistics

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np

from VesselEMPy.io import digest_file, write_json


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();out=args.output.resolve()
    assert json.loads((out/'status.json').read_text())['status']=='complete'
    plan=json.loads((out/'plan.json').read_text())
    result=json.loads((out/'export.json').read_text())
    resources=json.loads((out/'resources.json').read_text())
    validation=json.loads((out/'validation.json').read_text())
    benchmark=Path(plan['benchmark'])
    measurements=json.loads((benchmark/'results.json').read_text())
    grouped={w:[r for r in measurements if r['workers']==w] for w in [0,1,2,4,8]}
    times={w:statistics.median(r['resource']['seconds'] for r in group) for w,group in grouped.items()}
    names=['Original serial','Shared pass: 1','2 workers','4 workers','8 workers']
    fig,axes=plt.subplots(1,2,figsize=(11,4.4),layout='constrained')
    for ax,field,label in [(axes[0],'seconds','Seconds for both outputs'),
                          (axes[1],'average_cpu_equivalents','Average CPUs used')]:
        values=[[r['resource'][field] for r in group] for group in grouped.values()]
        ax.bar(range(5),[statistics.median(v) for v in values],color=['#9ba9ae','#4f88a6','#408da3','#298e89','#257f6b'])
        for i,v in enumerate(values):ax.scatter([i-.06,i+.06],v,c='black',s=18,zorder=3)
        ax.set_xticks(range(5),names,rotation=20,ha='right');ax.set_ylabel(label)
        ax.spines[['top','right']].set_visible(False)
    fig.suptitle('Controlled crop benchmark: two runs per configuration')
    fig.savefig(out/'worker_scaling.png',dpi=160);fig.savefig(out/'worker_scaling.pdf');plt.close(fig)

    colors=['#ffffff','#9ba9ae','#e29b36','#9d68bc','#35a78d','#557dc8','#237fbd']
    cmap=ListedColormap(colors);norm=BoundaryNorm(np.arange(-.5,7.5),7)
    source=Path(plan['source_run'])
    paths=[source.parent/'volume/segmentation.h5',out/'upper3/segmentation.h5',out/'upper10/segmentation.h5']
    fig,axes=plt.subplots(3,3,figsize=(15,10.7))
    for col,path in enumerate(paths):
        with h5py.File(path,'r') as f:
            for row,z in enumerate([128,320,512]):
                values=f['main'][z,::2,::2]
                ax=axes[row,col]
                ax.imshow(values,cmap=cmap,norm=norm,interpolation='nearest',
                    extent=[282.112,282.112+5144*.256,245.760+3570*.256,245.760])
                if col==0:ax.set_ylabel(f'Z = {(316160+1280*z)/1000:.1f} µm\nGlobal Y (µm)')
                if row==0:ax.set_title(['Original classes','Upper filter: 3 CCs','Upper filter: 10 CCs'][col])
                if row==2:ax.set_xlabel('Global X (µm)')
    labels=['Capillary-like','Upper','Lower (unchanged)','Penetrating','Other (original only)','Transition']
    fig.legend([Patch(color=c) for c in colors[1:]],labels,loc='lower center',ncol=6,frameon=False)
    fig.suptitle('Matched Z slices from the classified volumes (2× display subsampling)')
    fig.subplots_adjust(left=.065,right=.99,top=.92,bottom=.09,wspace=.18,hspace=.18)
    fig.savefig(out/'matched_volume_slices.png',dpi=170)
    fig.savefig(out/'matched_volume_slices.pdf');plt.close(fig)

    class_names={1:'Capillary-like',2:'Upper thick transverse',3:'Lower thick transverse',4:'Penetrating candidate',6:'Transition candidate'}
    rows=[f"| {k} | {name} | {result['variants']['upper3']['voxel_counts'][str(k)]:,} | "
          f"{result['variants']['upper10']['voxel_counts'][str(k)]:,} |" for k,name in class_names.items()]
    bench_rows=[]
    for name,(w,group) in zip(names,grouped.items()):
        seconds=[r['resource']['seconds'] for r in group]
        bench_rows.append(f'| {name} | {times[w]:.2f} | {min(seconds):.2f}–{max(seconds):.2f} |')
    text=f'''# Upper-context classified volumes — November 8, 2026

Both requested classifications are now applied to the complete vessel volume.
They use the accepted stud-cleaned skeleton and its existing, hash-verified branch
ownership. No new fitting, pruning, junction merging, mask repair, or nearest-seed
calculation was performed. Original inputs and earlier completed results are intact.

## Outputs

- **Largest 3 upper CCs:** [precomputed volume and skeletons](upper3/precomputed/),
  [HDF5](upper3/segmentation.h5), [class legend](upper3/class_legend.json).
- **Largest 10 upper CCs:** [precomputed volume and skeletons](upper10/precomputed/),
  [HDF5](upper10/segmentation.h5), [class legend](upper10/class_legend.json).

Use each `precomputed/` directory as a Neuroglancer segmentation source. Both
include matching `skeletons/` and segment names. These are local exports, not
new hosted URLs. Resolution XYZ is **256,256,1280 nm**, voxel offset XYZ is
**1102,960,247**, and physical offset XYZ is **282112,245760,316160 nm**.
Volume shape is **624 × 3570 × 5144 ZYX**. HDF5 uses dataset `main`, ZYX axes.
Precomputed chunks remain **256 × 256 × 32 XYZ**, using uint32 compressed segmentation.

Each variant includes `graph.npz` with node attribute `upper3_context_class` or
`upper10_context_class`. Dense zero is background; unowned shared junctions retain
sparse zero, with their endpoint geometry included in each class skeleton.

## Applied classification

Upper CC filtering comes first. Retain whole penetrating CCs only if directly
connected to retained upper anchors. Pool unsupported penetrating branches with
other noncapillaries and rejected upper fragments. Individual pooled branches
directly touching retained upper or penetrating branches become **class 6 transition
candidates**. The rest become capillary-like. Transitions do not propagate.

All original capillary-like branches remain fixed. All 151 original lower candidate
branches remain unchanged and are not anchors. Final class 5 is empty. This is an
upper-only experiment: lower-supported vessels are not protected by a lower-side
rule yet. These categories do not establish arterial/venous identity or prove that
every demoted branch is anatomically a capillary.

| ID | Class | 3-CC vessel voxels | 10-CC vessel voxels |
|---|---|---:|---:|
{chr(10).join(rows)}

Both volumes contain exactly **228,458,601 vessel voxels**, with no missing vessel
voxels or labels outside the original selected mask. Original classification
changes are 66,670,768 voxels (29.18%) for the 3-CC filter and 57,611,070 (25.22%)
for the 10-CC filter, from exact saved branch territory counts. These are label
changes, not anatomical accuracy scores.

![Matched slices](matched_volume_slices.png)

## Full-volume execution and verification

The complete **two-volume export took {resources['seconds']:.2f} seconds**,
including input verification, graph copies, compressed outputs, skeletons, and
sampled precomputed readback. Its volume-writing kernel took
**{result['execution']['seconds']:.2f} seconds** for all 1,540 tiles.
Eight process workers ran within the existing eight-CPU / 64-GiB allocation.
Complete-export CPU use averaged **{resources['average_cpu_equivalents']:.2f} CPUs**;
sampled peak summed process-tree RSS was **{resources['peak_process_tree_rss_gib']:.2f} GiB**.
Summed RSS counts shared pages per process and is a conservative sampled measure.

Separate exhaustive validation took **{validation['seconds']:.2f} seconds**.
Every voxel in both HDF5 outputs and both precomputed outputs equals the intended
lookup on the saved branch-ID volume. Branch counts exactly equal the earlier
saved counts. Original graph arrays and node attributes match, all class skeletons
are byte-identical to the verified previews, and input hashes are unchanged.
Each set of class skeletons covers all **1,999,547 source edges**.

The source class-preview copy in shared storage was incomplete at startup, so
complete original inputs were read from their recorded home-directory paths.
All new outputs, logs and reports are in the requested shared analysis location.

## Parallel-processing investigation

The original nearest-seed stage uses eight query workers but has serial work
around those queries. Its earlier 851-second ownership calculation is unnecessary
for these class changes. The separate class exporter was serial.

The new exporter shares each source/mask tile read between both class tables,
counts foreground branches once per tile, and distributes independent
**32 × 512 × 512 ZYX tiles** across processes. Workers compress HDF5 chunks and
return them to one parent writer; no HDF5 file has concurrent writers. Workers
write disjoint precomputed chunks. Input handles are opened separately after
process spawning, and native-library threads are limited to one per process.

The controlled benchmark uses three real 97 × 1010 × 1001 crops with the original
HDF5 storage layouts, exporting both tables. Each setting ran twice in forward
and reverse worker order on warm filesystem caches. Graph/skeleton export and
correctness checks are excluded equally from timed kernels.

| Configuration | Median seconds | Range |
|---|---:|---:|
{chr(10).join(bench_rows)}

Eight workers give a **{times[0]/times[8]:.2f}×** crop speedup over the original
serial workflow. Four deliver most of that benefit. All ten benchmark runs matched
every voxel in both output formats; 13 focused tests passed, including ragged
edges, offsets, parallel tiles, sparse class IDs and source/mask rejection.
The prior 278-second full export was for one table under a different cache/run
state, so it is context rather than a controlled full-volume speedup measurement.

![Worker scaling](worker_scaling.png)

## Evidence and reproduction

- [plan.json](plan.json): input paths, source hashes, selected variants and resources.
- [export.json](export.json), [resources.json](resources.json): counts and measured timing.
- [validation.json](validation.json): exhaustive equality and source preservation.
- Each variant's `projection.json`, `branch_classes.csv`, `class_legend.json`, and
  `graph.npz` preserve its classes, registration and provenance.
- [benchmark measurements](../class_projection_benchmark_2026-11-08/results.json)
  contain per-phase and per-run resource measurements.
- `source_snapshot/` and `artifact_sha256.json` preserve implementation and outputs.

Driver: `scripts/project_upper_context_volumes.py`. Opt-in CLI for a single table:
`python -m VesselEMPy project-classes ... --projection-workers 8 --precomputed`.
The original serial default and production ownership-stage code remain unchanged.
'''
    (out/'README.md').write_text(text)
    import markdown
    body=markdown.markdown(text,extensions=['tables','fenced_code'])
    (out/'README.html').write_text('<!doctype html><meta charset="utf-8"><style>'
        'body{font:16px/1.6 system-ui;max-width:1100px;margin:40px auto;padding:0 25px;color:#17232b}'
        'img{max-width:100%}table{border-collapse:collapse}td,th{border:1px solid #cbd4da;padding:7px 12px}'
        'code{background:#eef2f4;overflow-wrap:anywhere}a{color:#165b99}</style>'+body)
    target=out/'source_snapshot/scripts'/Path(__file__).name
    shutil.copy2(__file__,target)
    write_json(out/'artifact_sha256.json',{str(p.relative_to(out)):digest_file(p)
        for p in out.rglob('*') if p.is_file() and p.name!='artifact_sha256.json'})
    print(json.dumps(dict(report=str(out/'README.html'),status='complete')),flush=True)


if __name__=='__main__':main()
