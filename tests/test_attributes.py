import csv
import json

import h5py
import numpy as np
import pytest
import yaml

from VesselEMPy.attributes import class_lookup,attach_attribute,project_classes
from VesselEMPy.io import save_arrays,digest_file,write_json,load_arrays


@pytest.fixture
def source(tmp_path):
    root=tmp_path/'source';root.mkdir()
    spacing=[1280,256,256]
    data=dict(vertices=np.array([[1280,512,768],[2560,512,768],[3840,512,768]],float),
        edges=np.array([[0,1],[1,2]]),radius=np.array([256.,512.,256.]),
        branch=np.array([1,0,2],np.uint32),object_id=np.ones(3,int))
    save_arrays(root/'graph.npz',**data)
    write_json(root/'branches.json',[dict(id=1,nodes=[0,1]),dict(id=2,nodes=[1,2])])
    volume=np.zeros((5,7,9),np.uint32);volume[1:3,2:4,3:5]=1;volume[3:5,2:4,3:5]=2
    with h5py.File(root/'segmentation.h5','w') as f:
        ds=f.create_dataset('main',data=volume);ds.attrs.update(dict(attribute='branch',axes='ZYX',voxel_size_nm=spacing))
    with h5py.File(root/'input.h5','w') as f:f['main']=(volume>0).astype(np.uint8)
    cfg=dict(input=dict(path=str(root/'input.h5'),dataset='main',labels=[1],voxel_size_nm=spacing))
    (root/'resolved-config.yaml').write_text(yaml.safe_dump(cfg))
    for stage,files in [('graph',['graph.npz','branches.json']),('segment',['segmentation.h5'])]:
        write_json(root/(stage+'.stage.json'),dict(status='complete',artifacts={n:digest_file(root/n) for n in files}))
    table=tmp_path/'classes.csv';table.write_text('branch_id,class_id,class_name\n1,7,upper\n2,42,lower\n')
    return root,table,volume


def test_class_table_rejects_incomplete_duplicate_zero_and_unknown(tmp_path):
    p=tmp_path/'table.csv'
    for rows in ['1,3\n','1,3\n1,4\n','1,0\n2,4\n','1,3\n3,4\n']:
        p.write_text('branch_id,class_id\n'+rows)
        with pytest.raises(ValueError):class_lookup(p,[1,2])


def test_attribute_preserves_shared_junction_and_original_graph(source):
    root,table,_=source;g=load_arrays(root/'graph.npz');lut,_=class_lookup(table,[1,2])
    new=attach_attribute(g,lut,'candidate')
    np.testing.assert_array_equal(new['candidate'],[7,0,42])
    assert 'candidate' not in g
    for key in g:np.testing.assert_array_equal(g[key],new[key])
    with pytest.raises(ValueError):attach_attribute(g,lut,'branch')


@pytest.mark.parametrize('workers', [1, 2])
def test_projection_and_precomputed_roundtrip_with_anisotropy_offset_and_edge_chunks(source,tmp_path,workers):
    from cloudvolume import CloudVolume,Skeleton
    root,table,volume=source;out=tmp_path/'out';offset=[11,13,17]
    report=project_classes(root,table,out,attribute='candidate',precomputed=True,
        expected_graph_sha256=digest_file(root/'graph.npz'),voxel_offset_xyz=offset,chunk_xyz=(8,8,4),workers=workers)
    expected=np.array([0,7,42],np.uint32)[volume]
    with h5py.File(out/'segmentation.h5') as f:np.testing.assert_array_equal(f['main'][:],expected)
    cv=CloudVolume('file://'+str(out/'precomputed'),fill_missing=False,progress=False)
    got=np.asarray(cv[11:20,13:20,17:22])[...,0].transpose(2,1,0)
    np.testing.assert_array_equal(got,expected)
    assert cv.info['scales'][0]['resolution']==[256,256,1280]
    assert cv.info['scales'][0]['voxel_offset']==offset
    assert report['selected_voxels']==report['assigned_nonzero_voxels']==16
    assert report['nonzero_outside_selection']==report['unassigned_selected_voxels']==0
    assert report['voxel_counts']=={'7':8,'42':8}
    info=json.loads((out/'precomputed/skeletons/info').read_text())
    skel=Skeleton.from_precomputed((out/'precomputed/skeletons/7').read_bytes(),vertex_attributes=info['vertex_attributes'])
    np.testing.assert_allclose(skel.vertices,[[768+11*256,512+13*256,1280+17*1280],[768+11*256,512+13*256,2560+17*1280]])
    np.testing.assert_array_equal(skel.candidate,[7,7])


@pytest.mark.parametrize('workers', [1, 2])
def test_wrong_graph_and_changed_source_rejected(source,tmp_path,workers):
    root,table,_=source
    with pytest.raises(ValueError,match='different graph'):project_classes(root,table,tmp_path/'a',expected_graph_sha256='bad',workers=workers)
    with h5py.File(root/'segmentation.h5','r+') as f:f['main'][0,0,0]=1
    with pytest.raises(ValueError,match='hash mismatch'):project_classes(root,table,tmp_path/'b',workers=workers)


@pytest.mark.parametrize('workers', [1, 2])
def test_mismatched_mask_rejected(source,tmp_path,workers):
    root,table,_=source
    with h5py.File(root/'input.h5','r+') as f:f['main'][0,0,0]=1
    with pytest.raises(ValueError,match='exactly cover'):project_classes(root,table,tmp_path/'out',workers=workers)


def test_parallel_variants_exact_with_disjoint_chunks_and_ragged_edges(tmp_path):
    from cloudvolume import CloudVolume
    from VesselEMPy.class_projection import project_volume_chunks
    shape = (17, 129, 257)
    rng = np.random.default_rng(3)
    volume = rng.integers(0, 4, shape, dtype=np.uint32)
    with h5py.File(tmp_path/'source.h5', 'w') as f:
        f.create_dataset('main', data=volume, chunks=(5, 11, 19), compression='gzip')
    with h5py.File(tmp_path/'mask.h5', 'w') as f:
        f.create_dataset('mask', data=np.where(volume>0, 9, 0).astype(np.uint8))
    tables = [np.array([0, 7, 42, 7], np.uint32), np.array([0, 3, 4, 99], np.uint32)]
    variants = []
    for i, lut in enumerate(tables):
        out = tmp_path/str(i); out.mkdir()
        variants.append(dict(lut=lut, out=out, attribute='category', precomputed=True,
            names={int(k):str(k) for k in np.unique(lut[1:])}))
    report = project_volume_chunks(tmp_path/'source.h5', tmp_path/'mask.h5', 'mask', [9],
        variants, shape=shape, spacing=[1280,256,256], offset=[11,13,17], workers=2,
        chunk_xyz=(128,128,8), progress=False)
    assert report['tiles'] > 2
    np.testing.assert_array_equal(report['branch_counts'][1:], np.bincount(volume.ravel())[1:])
    assert report['selected_voxels'] == np.count_nonzero(volume)
    for v in variants:
        expected = v['lut'][volume]
        with h5py.File(v['out']/'segmentation.tmp.h5', 'r') as f:
            np.testing.assert_array_equal(f['main'][:], expected)
        cv=CloudVolume('file://'+str(v['out']/'precomputed.partial'), progress=False, fill_missing=False)
        got=np.asarray(cv[11:268,13:142,17:34])[...,0].transpose(2,1,0)
        np.testing.assert_array_equal(got, expected)
