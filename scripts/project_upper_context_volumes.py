"""Export both accepted upper-context previews without recomputing ownership."""
from VesselEMPy.research_paths import research_path
import argparse
import json
from pathlib import Path
import shutil
import time

import h5py
import numpy as np
from cloudvolume import CloudVolume, Skeleton

from VesselEMPy.profiling import measured
from VesselEMPy.attributes import class_lookup
from VesselEMPy.class_projection import project_class_variants
from VesselEMPy.io import digest_file, load_arrays, write_json

PAPER=research_path('paper')
SOURCE=PAPER/'analysis/cleaned_classification_volume_2026-11-08/branch_run'
CLASS=PAPER/'analysis/upper_context_postprocess_2026-11-08'
EXPECTED='da186f634be70450d8496cb9c03cf0ee3bd3a9304256972d2694652d4891c545'


def validate(out, run):
    branches=json.loads((SOURCE/'branches.json').read_text())
    graph=load_arrays(SOURCE/'graph.npz')
    expected_counts=json.loads((SOURCE/'segmentation.json').read_text())['voxel_counts']
    assert run['branch_voxel_counts']==expected_counts
    variants=[]
    for k in [3,10]:
        path=out/f'upper{k}'
        lut,_=class_lookup(CLASS/f'upper{k}/branch_classes.csv',[b['id'] for b in branches])
        attributed=load_arrays(path/'graph.npz')
        for name,value in graph.items():np.testing.assert_array_equal(attributed[name],value)
        np.testing.assert_array_equal(attributed[f'upper{k}_context_class'],lut[graph['branch']])
        pre=path/'precomputed'
        cv=CloudVolume('file://'+str(pre),fill_missing=False,progress=False)
        assert cv.info['scales'][0]['resolution']==[256,256,1280]
        assert cv.info['scales'][0]['voxel_offset']==[1102,960,247]
        info=json.loads((pre/'skeletons/info').read_text())
        edges=0
        for label in np.unique(lut[1:]):
            sk=Skeleton.from_precomputed((pre/f'skeletons/{label}').read_bytes(),vertex_attributes=info['vertex_attributes'])
            np.testing.assert_array_equal(getattr(sk,f'upper{k}_context_class'),np.full(len(sk.vertices),label,np.uint32))
            # Compare exact bytes to the earlier independently verified skeleton export.
            assert (pre/f'skeletons/{label}').read_bytes()==(CLASS/f'upper{k}/precomputed_skeletons/{label}').read_bytes()
            edges+=len(sk.edges)
        assert edges==len(graph['edges'])
        variants.append((path,lut,cv))
    # One bounded reference read per slab; every voxel of both output formats.
    with h5py.File(SOURCE/'segmentation.h5','r',rdcc_nbytes=128*1024**2) as f:
        ds=f['main'];shape=ds.shape;n=shape[0]
        for z in range(0,n,32):
            block=ds[z:z+32]
            for path,lut,cv in variants:
                want=lut[block]
                with h5py.File(path/'segmentation.h5','r') as g:
                    np.testing.assert_array_equal(g['main'][z:z+32],want)
                got=np.asarray(cv[1102:1102+ds.shape[2],960:960+ds.shape[1],247+z:247+z+len(block)])[...,0].transpose(2,1,0)
                np.testing.assert_array_equal(got,want)
                del got,want
            print(json.dumps(dict(stage='full_output_validation',z_completed=min(z+32,n),z_total=n)),flush=True)
    return dict(all_hdf5_voxels_equal_lookup=True,all_precomputed_voxels_equal_lookup=True,
        exact_cached_branch_counts=True,source_geometry_and_node_attributes_exact=True,
        skeletons_byte_identical_to_preview=True,full_skeleton_edges=len(graph['edges']),
        foreground_voxels=sum(expected_counts.values()),shape_zyx=list(shape))


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--workers',type=int,required=True);parser.add_argument('--benchmark',type=Path,required=True)
    args=parser.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
    keep=[SOURCE/n for n in ['graph.npz','branches.json','segmentation.h5','segmentation.json']]
    keep += [CLASS/f'upper{k}/{name}' for k in [3,10] for name in ['branch_classes.csv','class_legend.json']]
    before={str(p):digest_file(p) for p in keep}
    write_json(out/'plan.json',dict(source_run=str(SOURCE),class_preview=str(CLASS),workers=args.workers,
        benchmark=str(args.benchmark),versions=[3,10],expected_graph_sha256=EXPECTED,
        method='Reuse verified branch ownership; process both lookups per input tile.',
        source_hashes=before))
    write_json(out/'status.json',dict(status='running'))
    variants={f'upper{k}':dict(class_table=CLASS/f'upper{k}/branch_classes.csv',destination=out/f'upper{k}',
        attribute=f'upper{k}_context_class',legend=CLASS/f'upper{k}/class_legend.json') for k in [3,10]}
    try:
        with measured() as resources:
            result=project_class_variants(SOURCE,variants,workers=args.workers,precomputed=True,
                voxel_offset_xyz=[1102,960,247],expected_graph_sha256=EXPECTED)
        write_json(out/'export.json',result);write_json(out/'resources.json',resources)
        tick=time.perf_counter()
        with measured() as validation_resources:
            checks=validate(out,result)
        checks['seconds']=time.perf_counter()-tick
        checks['input_hashes_unchanged']=all(digest_file(p)==h for p,h in before.items())
        assert checks['input_hashes_unchanged']
        write_json(out/'validation.json',checks)
        write_json(out/'validation_resources.json',validation_resources)
        repo=Path(__file__).resolve().parents[1]
        files=['src/VesselEMPy/class_projection.py','src/VesselEMPy/attributes.py','src/VesselEMPy/cli.py',
            'scripts/project_upper_context_volumes.py','scripts/benchmark_class_projection.py','tests/test_attributes.py']
        for name in files:
            p=out/'source_snapshot'/name;p.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(repo/name,p)
        write_json(out/'status.json',dict(status='complete',export_seconds=resources['seconds'],validation_seconds=checks['seconds']))
    except BaseException as error:
        write_json(out/'status.json',dict(status='failed',error=str(error)));raise


if __name__=='__main__':main()
