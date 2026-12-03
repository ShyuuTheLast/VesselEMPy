import json

import h5py
import numpy as np
import pytest
import yaml

from VesselEMPy.cli import main
from VesselEMPy.io import digest_file, load_arrays, save_arrays, write_json
from VesselEMPy.saved_cleanup import prune_saved_studs


@pytest.fixture
def saved_run(tmp_path):
    source = tmp_path / 'source'
    source.mkdir()
    # A folded terminal branch with a short chord, two long arms, and an
    # isolated vertex. The latter must survive both NPZ and skeleton export.
    vertices = np.array([[4, 5, 112], [4, 9, 112], [4, 9, 116], [4, 5, 113],
                         [4, 5, 12], [4, 5, 212], [4, 1, 1]], dtype=float)
    edges = np.array([[0, 1], [1, 2], [2, 3], [0, 4], [0, 5]], dtype=int)
    data = dict(vertices=vertices, edges=edges, radius=np.ones(len(vertices)),
                object_id=np.ones(len(vertices), dtype=int))
    save_arrays(source / 'skeleton.npz', **data)
    mask = np.zeros((10, 14, 225), dtype=np.uint8)
    mask[3:6, 4:7, 12:213] = 1
    mask[3:6, 5:11, 111:118] = 1
    mask[4, 1, 1] = 1
    with h5py.File(source / 'input.h5', 'w') as f:
        f['main'] = mask
    cfg = dict(input=dict(path=str(source / 'input.h5'), dataset='main',
                          labels=[1], voxel_size_nm=[1, 1, 1]),
               skeleton=dict(thinning=dict(closing_radius_nm=0, fill_holes=False,
                                            prune_factor=2, protect_face_tips=False)))
    (source / 'resolved-config.yaml').write_text(yaml.safe_dump(cfg))
    write_json(source / 'skeleton-thinning.json', dict(
        cropped_shape=list(mask.shape), original_shape=list(mask.shape),
        offset_zyx_voxels=[0, 0, 0], original_foreground=int(mask.sum())))
    return source, data


def test_saved_cleanup_cli_preserves_source_topology_and_coordinates(saved_run, tmp_path):
    from cloudvolume import Skeleton

    source, data = saved_run
    hashes = {p.name: digest_file(p) for p in source.iterdir()}
    out = tmp_path / 'cleaned'
    assert main(['prune-studs', '--source-run', str(source), '--destination', str(out),
                 '--offset-xyz-nm', '11', '13', '17']) == 0
    report = json.loads((out / 'report.json').read_text())
    assert report['cleanup']['removed_nodes'] == 3
    assert report['before']['components'] == report['after']['components'] == 2
    assert report['before']['cycle_rank'] == report['after']['cycle_rank'] == 0
    keep = [0, 4, 5, 6]
    result = load_arrays(out / 'skeleton.npz')
    for key in ['vertices', 'radius', 'object_id']:
        np.testing.assert_array_equal(result[key], data[key][keep])
    with np.load(out / 'node_mapping.npz') as mapping:
        np.testing.assert_array_equal(mapping['original_node_ids'], keep)
        np.testing.assert_array_equal(mapping['old_to_new'], [0, -1, -1, -1, 1, 2, 3])
    info = json.loads((out / 'precomputed_skeletons/info').read_text())
    skeleton = Skeleton.from_precomputed((out / 'precomputed_skeletons/1').read_bytes(),
                                         vertex_attributes=info['vertex_attributes'])
    np.testing.assert_array_equal(skeleton.original_node_id, keep)
    np.testing.assert_allclose(skeleton.vertices, data['vertices'][keep, ::-1] + [11, 13, 17])
    assert hashes == {p.name: digest_file(p) for p in source.iterdir()}
    with pytest.raises(FileExistsError, match='new output'):
        prune_saved_studs(source, out)


@pytest.mark.parametrize('args', [
    ['prune-studs'],
    ['prune-studs', '--source-run', 'source', '--destination', 'out', '--force'],
    ['prune-studs', '--source-run', 'source', '--destination', 'out', '--precomputed'],
    ['prune-studs', '--source-run', 'source', '--destination', 'out', '--submit'],
    ['graph', '--class-column', 'custom'],
    ['graph', '--attribute-name', 'custom'],
    ['graph', '--voxel-offset-xyz', '1', '2', '3'],
    ['project-classes', '--source-run', 'source', '--destination', 'out', '--class-table', 'classes.csv',
     '--offset-xyz-nm', '1', '2', '3'],
])
def test_cli_rejects_inapplicable_options_before_writing(args):
    with pytest.raises(SystemExit) as exc:
        main(args)
    assert exc.value.code == 2
