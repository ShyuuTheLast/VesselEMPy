import numpy as np
import pytest
from scipy.spatial.distance import pdist

from VesselEMPy.io import save_arrays, write_json
from VesselEMPy.morphology import (
    branch_axes, geometric_features, orientation_block, quarter_vector,
    standardize, tensor_coordinates,
)


def test_known_branch_measurements_and_rigid_translation():
    points = np.array([[0, 0, 0], [0, 3, 0], [0, 6, 0]], dtype=float)
    radius = np.full(3, 2.)
    actual = geometric_features(points, radius)
    assert actual['length_um'] == actual['chord_um'] == 6
    assert actual['straightness'] == actual['tortuosity_path_over_chord'] == 1
    assert actual['radius_median_um'] == actual['radius_arc_mean_um'] == 2
    assert actual['radius_cv'] == actual['end_radius_asymmetry'] == 0
    assert actual['y_axis_alignment'] == 1
    shifted = geometric_features(points + [7, 11, 13], radius)
    for key, value in actual.items():
        if not key.startswith('local_'):
            assert shifted[key] == pytest.approx(value)
    np.testing.assert_array_equal(quarter_vector(points, np.array([0., 3., 6.])), [0, 1, 0])


def test_orientation_does_not_depend_on_axis_sign_or_rigid_rotation():
    rng = np.random.default_rng(13)
    axes = rng.normal(size=(100, 3))
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    np.testing.assert_allclose(tensor_coordinates(axes), tensor_coordinates(-axes))
    encoded, _ = orientation_block(axes)
    rotated, _ = orientation_block(axes @ rotation)
    np.testing.assert_allclose(pdist(encoded), pdist(rotated), atol=1e-12)
    assert np.var(encoded, axis=0).sum() == pytest.approx(1.)
    with pytest.raises(ValueError, match='variability'):
        orientation_block(np.tile([0, 1, 0], (3, 1)))


def test_preprocessing_fits_only_selected_rows():
    values = np.array([[1, 10], [3, 10], [np.nan, 999]], dtype=float)
    result, stats = standardize(values, np.array([0, 1]))
    np.testing.assert_allclose(stats['imputation_median'], [2, 10])
    np.testing.assert_allclose(stats['mean'], [2, 10])
    np.testing.assert_allclose(result[:2], [[-1, 0], [1, 0]])
    assert result[2, 0] == 0


def test_saved_branch_axes_use_explicit_run_units_and_requested_order(tmp_path):
    vertices = np.array([[0, 0, 0], [0, 3000, 0], [0, 6000, 0], [0, 0, 4000]], dtype=float)
    save_arrays(tmp_path / 'graph.npz', vertices=vertices)
    write_json(tmp_path / 'branches.json', [dict(id=1, nodes=[0, 1, 2]), dict(id=2, nodes=[0, 3])])
    result = branch_axes([2, 1], tmp_path)
    np.testing.assert_allclose(result['length_um'], [4, 6])
    np.testing.assert_allclose(result['chord_um'], [4, 6])
    np.testing.assert_allclose(result['chord_axis'], [[0, 0, 1], [0, 1, 0]])
