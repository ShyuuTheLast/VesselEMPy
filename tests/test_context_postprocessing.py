import numpy as np
import pytest

from VesselEMPy.context_postprocessing import morphology_context_labels, upper_context_labels


def fixture_graph():
    labels = np.array([2, 4, 4, 5, 5, 1, 4, 4, 2, 4, 3, 5], np.uint32)
    edges = np.array([(1, 2), (2, 3), (3, 4), (4, 5), (4, 7), (7, 8),
                      (9, 10), (3, 6), (11, 12)], np.int64)
    return labels, edges


def test_component_retention_one_branch_transition_and_filtered_anchor():
    labels, edges = fixture_graph(); before = labels.copy(); before_edges = edges.copy()
    result = upper_context_labels(labels, edges, [1])
    # The whole 2--3 penetrating CC survives. Class-5 branch 4 is transition;
    # branch 5 beyond it is capillary. Penetrating 7--8 cannot use 4 as an anchor.
    # Filtered-out upper 9 cannot protect its neighboring penetrating branch 10.
    assert result['final_labels'].tolist() == [2, 4, 4, 6, 1, 1, 1, 1, 1, 1, 3, 1]
    assert result['after_upper_filter'][8] == 5
    assert result['after_penetrating_filter'][6] == 5
    assert result['penetrating_cc_by_branch'][1] == result['penetrating_cc_by_branch'][2]
    assert result['penetrating_cc_by_branch'][6] == result['penetrating_cc_by_branch'][7]
    assert np.array_equal(labels, before) and np.array_equal(edges, before_edges)


def test_explicit_lower_pooling_does_not_propagate_transition():
    labels, edges = fixture_graph(); edges = np.vstack([edges, [3, 11]])
    result = upper_context_labels(labels, edges, [1, 9], keep_lower=False)
    assert result['final_labels'][9] == 4  # Anchor 9 now retained.
    assert result['final_labels'][10] == 6  # Former lower branch touches kept class 4.
    assert result['final_labels'][11] == 1  # Its residual neighbor does not become transition.
    assert result['final_labels'][5] == 1  # Existing capillary stays fixed beside class 4.


def test_upper_filter_must_select_whole_components():
    labels, edges = fixture_graph(); edges = np.vstack([edges, [1, 9]])
    with pytest.raises(ValueError, match='complete original upper CCs'):
        upper_context_labels(labels, edges, [1])
    with pytest.raises(ValueError, match='original class 2'):
        upper_context_labels(labels, edges, [6])


def test_isolated_penetrating_and_residual_branches_become_capillary():
    result = upper_context_labels(np.array([2, 4, 5, 1, 3]), [], [1])
    assert result['final_labels'].tolist() == [2, 1, 1, 1, 3]


def test_morphology_keeps_disconnected_cc_and_promotes_only_individual_connectors():
    labels = np.array([2, 4, 4, 5, 5, 5, 1, 3, 5, 5, 4, 4, 2, 5], np.uint32)
    endpoints = np.array([(0, 1), (4, 5), (5, 6), (1, 4), (1, 7), (7, 8),
                          (4, 9), (4, 10), (4, 11), (11, 12), (20, 21), (21, 22),
                          (30, 31), (31, 32)], np.int64)
    original, original_endpoints = labels.copy(), endpoints.copy()
    result = morphology_context_labels(labels, endpoints, [1], [2, 3])
    # The selected 2--3 CC needs no direct upper contact. Only branch 4 bridges
    # the distinct upper and penetrating endpoints; residual 9 is one step off.
    # Original capillary 7 and lower 8 remain fixed. Rejected upper 13 cannot
    # anchor 14, and rejected penetrating CC 11--12 does not retain itself.
    assert result['connector_ids'] == [4]
    assert result['retained_penetrating_ids'] == [2, 3]
    assert result['final_labels'].tolist() == [2, 4, 4, 4, 6, 1, 1, 3, 6, 1, 1, 1, 1, 1]
    assert np.array_equal(labels, original)
    assert np.array_equal(endpoints, original_endpoints)


def test_same_junction_side_branch_is_transition_not_connector():
    # Upper 1 and penetrating 2 meet at node1. Branch3 exits that same junction
    # but does not lie between them; branch4 loops back to the same junction.
    result = morphology_context_labels([2, 4, 5, 5],
        np.array([(0, 1), (1, 2), (1, 3), (1, 1)]), [1], [2])
    assert result['connector_ids'] == []
    assert result['same_junction_only_candidate_ids'] == [3, 4]
    assert result['final_labels'].tolist() == [2, 4, 6, 6]


def test_connector_promotion_is_simultaneous_and_transition_uses_new_connectors():
    # Branch3 is a proper U--P connector. Branch4 touches U at one end and only
    # the new connector at the other: it must NOT trigger recursive promotion.
    # Branch5 is one branch off the connector and becomes transition; branch6
    # beyond branch5 does not. Sharing a residual CC does not promote it all.
    labels = [2, 4, 5, 5, 5, 5]
    endpoints = np.array([(0, 1), (4, 5), (1, 4), (0, 1), (1, 7), (7, 8)])
    result = morphology_context_labels(labels, endpoints, [1], [2])
    assert result['connector_ids'] == [3]
    assert result['final_labels'].tolist() == [2, 4, 4, 6, 6, 1]


def test_two_branch_connector_chain_is_not_promoted_and_lower_does_not_anchor():
    result = morphology_context_labels([2, 4, 5, 5, 3, 5, 4, 5],
        np.array([(0, 1), (4, 5), (1, 2), (2, 4), (10, 11), (11, 12), (20, 21), (21, 22)]),
        [1], [2, 7])
    # 3--4 is two residual branches between U and P, so both are transition.
    # Completely disconnected penetrating7 is retained by morphology and
    # anchors transition8. Lower5 is fixed but does not support residual6.
    assert result['connector_ids'] == []
    assert result['final_labels'].tolist() == [2, 4, 6, 6, 3, 1, 4, 6]


def test_morphology_rejected_penetrating_can_become_transition_by_upper_contact():
    result = morphology_context_labels([2, 4, 4, 4, 1],
        np.array([(0, 1), (1, 2), (2, 3), (10, 11), (1, 10)]), [1], [4])
    # Only one branch of the rejected 2--3 CC touches upper; its neighbor is
    # capillary. Original capillary5 remains fixed even when linking U to P.
    assert result['final_labels'].tolist() == [2, 6, 1, 4, 1]
    assert result['connector_ids'] == []


def test_morphology_selection_requires_whole_original_components():
    labels = [2, 2, 4, 4]
    endpoints = np.array([(0, 1), (1, 2), (5, 6), (6, 7)])
    with pytest.raises(ValueError, match='complete original class-2 CCs'):
        morphology_context_labels(labels, endpoints, [1], [3, 4])
    with pytest.raises(ValueError, match='complete original class-4 CCs'):
        morphology_context_labels(labels, endpoints, [1, 2], [3])
    with pytest.raises(ValueError, match='original class 4'):
        morphology_context_labels(labels, endpoints, [1, 2], [1])
