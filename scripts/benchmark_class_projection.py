"""Compare the existing serial exporter with bounded parallel class projection."""
from VesselEMPy.research_paths import research_path
from VesselEMPy.profiling import measured
import argparse
from contextlib import contextmanager
import json
from pathlib import Path
import resource
import threading
import time

import h5py
import numpy as np
import psutil
from cloudvolume import CloudVolume

from VesselEMPy.attributes import class_lookup
from VesselEMPy.class_projection import project_volume_chunks
from VesselEMPy.io import write_json

PAPER = research_path('paper')
SOURCE = PAPER/'analysis/cleaned_classification_volume_2026-11-08/branch_run'
MASK = research_path('shared') / 'mouse-full/mouse_full_lcc.h5'
CLASSES = PAPER/'analysis/upper_context_postprocess_2026-11-08'




def baseline(source, mask, variants, shape):
    """The original serial slab kernel, repeated for each table, with timers.

    Matches attributes.project_classes: 32-slice reads, mask validation, unique
    foreground class counts, normal gzip-1 HDF5 writes and CloudVolume writes.
    Graph loading/skeleton export/readback are outside both timed kernels.
    """
    totals = dict(read=0., validate_count_lookup=0., hdf5_write_compress=0., precomputed=0.)
    counts_by_variant = []
    for v in variants:
        out = v['out']; counts={str(k):0 for k in v['names']}
        info=CloudVolume.create_new_info(num_channels=1,layer_type='segmentation',data_type='uint32',
            encoding='compressed_segmentation',resolution=[256,256,1280],voxel_offset=[11,13,17],
            volume_size=list(shape[::-1]),chunk_size=[256,256,32],compressed_segmentation_block_size=[8,8,8])
        cv=CloudVolume('file://'+str(out/'precomputed.partial'),info=info,parallel=1,
            compress=False,progress=False,cache=False,fill_missing=False,non_aligned_writes=False)
        cv.commit_info()
        with h5py.File(source,'r',rdcc_nbytes=128*1024**2) as f,h5py.File(mask,'r') as m,h5py.File(out/'segmentation.tmp.h5','w') as g:
            ds=g.create_dataset('main',shape=shape,dtype=np.uint32,chunks=(8,128,128),compression='gzip',compression_opts=1)
            for z in range(0,shape[0],32):
                t=time.perf_counter()
                block=f['main'][z:z+32]; selected=np.isin(m['main'][z:z+32],[1])
                totals['read']+=time.perf_counter()-t;t=time.perf_counter()
                if block.max()>=len(v['lut']) or np.any(block<0):raise ValueError('Unknown branch')
                fg=block!=0
                if np.any(fg&~selected) or np.any(selected&~fg):raise ValueError('Mask mismatch')
                values=v['lut'][block]
                keys,ns=np.unique(values[fg],return_counts=True)
                for k,n in zip(keys,ns):counts[str(int(k))]+=int(n)
                totals['validate_count_lookup']+=time.perf_counter()-t;t=time.perf_counter()
                ds[z:z+len(values)]=values
                totals['hdf5_write_compress']+=time.perf_counter()-t;t=time.perf_counter()
                cv[11:11+shape[2],13:13+shape[1],17+z:17+z+len(values)]=np.asfortranarray(values.transpose(2,1,0))
                totals['precomputed']+=time.perf_counter()-t
        counts_by_variant.append(counts)
    return dict(serial_phase_seconds=totals,counts_by_variant=counts_by_variant)


def validate(source, variants, shape):
    """Exact comparison of EVERY benchmark voxel in HDF5 and precomputed."""
    with h5py.File(source,'r') as f:
        for v in variants:
            cv=CloudVolume('file://'+str(v['out']/'precomputed.partial'),progress=False,fill_missing=False)
            with h5py.File(v['out']/'segmentation.tmp.h5','r') as g:
                for z in range(0,shape[0],32):
                    want=v['lut'][f['main'][z:z+32]]
                    np.testing.assert_array_equal(g['main'][z:z+32],want)
                    got=np.asarray(cv[11:11+shape[2],13:13+shape[1],17+z:17+z+len(want)])[...,0].transpose(2,1,0)
                    np.testing.assert_array_equal(got,want)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
    # Timing montage only: representative regions, no anatomical re-registration.
    starts=[(0,0,0),(240,1280,2048),(527,2560,4143)];crop=(97,1010,1001)
    shape=(crop[0]*len(starts),crop[1],crop[2]);fixture=out/'fixture';fixture.mkdir()
    source=fixture/'branches.h5';mask=fixture/'mask.h5'
    with h5py.File(SOURCE/'segmentation.h5','r') as f,h5py.File(MASK,'r') as m, \
         h5py.File(source,'w') as g,h5py.File(mask,'w') as n:
        ds=g.create_dataset('main',shape=shape,dtype=np.uint32,chunks=f['main'].chunks,compression='gzip',compression_opts=4)
        ms=n.create_dataset('main',shape=shape,dtype=np.uint8,chunks=m['main'].chunks,compression='gzip',compression_opts=4)
        for i,a in enumerate(starts):
            sel=tuple(slice(x,x+s) for x,s in zip(a,crop));target=slice(i*crop[0],(i+1)*crop[0])
            ds[target]=f['main'][sel];ms[target]=m['main'][sel]
    tables=[]
    for k in [3,10]:
        lut,names=class_lookup(CLASSES/f'upper{k}/branch_classes.csv',np.arange(1,13038))
        tables.append(dict(lut=lut,names=names,attribute=f'upper{k}_context_class',precomputed=True))
    manifest=dict(source=str(SOURCE),mask=str(MASK),crop_starts_zyx=starts,crop_shape_zyx=crop,
        benchmark_shape_zyx=shape,voxels=int(np.prod(shape)),cpu_affinity=len(__import__('os').sched_getaffinity(0)),
        fixture_source_chunks_zyx=[10,56,161],fixture_mask_chunks_zyx=[20,112,161],
        cache_policy='Shared filesystem/cache warm; no cache flush. Forward then reverse worker order.',
        omitted_from_both_kernels='Graph loading, skeleton export and validation, measured separately from throughput.')
    write_json(out/'plan.json',manifest)
    results=[]
    for index,workers in enumerate([0,1,2,4,8,8,4,2,1,0]):
        name=f'{index:02d}_'+('original_serial' if workers==0 else f'chunk_workers_{workers}')
        run=out/name;run.mkdir();variants=[]
        for i,v in enumerate(tables):
            target=run/f'upper{[3,10][i]}';target.mkdir();variants.append(dict(v,out=target))
        print(json.dumps(dict(start=name)),flush=True)
        with measured() as resource_stats:
            if workers==0:
                stats=baseline(source,mask,variants,shape)
            else:
                stats=project_volume_chunks(source,mask,'main',[1],variants,shape=shape,
                    spacing=[1280,256,256],offset=[11,13,17],workers=workers,progress=False)
                stats.pop('branch_counts')
        started=time.perf_counter();validate(source,variants,shape)
        record=dict(name=name,workers=workers,resource=resource_stats,details=stats,
            every_hdf5_and_precomputed_voxel_exact=True,validation_seconds=time.perf_counter()-started)
        results.append(record);write_json(run/'measurement.json',record)
        write_json(out/'results.json',results)
        print(json.dumps(dict(done=name,**resource_stats)),flush=True)
    write_json(out/'status.json',dict(status='complete',runs=len(results)))


if __name__=='__main__':main()
