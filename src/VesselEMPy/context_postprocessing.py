"""Opt-in geometric label postprocessing from explicitly retained upper CCs.

This changes a copy of branch labels only. It never edits skeleton topology,
fits a model, propagates through transition branches, or infers flow direction.
"""
from collections import defaultdict

import networkx as nx
import numpy as np


def upper_context_labels(initial_labels, connectivity_edges, retained_upper_ids, *, keep_lower=True):
    """Apply one upper-anchored pass to frozen class IDs 1 through 5.

    IDs: 1 capillary-like; 2 upper candidate; 3 lower candidate;
    4 penetrating candidate; 5 residual noncapillary; 6 new transition candidate.
    Branch IDs are one-based and labels are in branch-ID order. Upper anchors
    must comprise complete components of the original class-2 induced graph.
    """
    source = np.asarray(initial_labels)
    if source.ndim != 1 or not len(source) or source.dtype.kind not in 'iu' or not np.all(np.isin(source, [1, 2, 3, 4, 5])):
        raise ValueError('Expected a nonempty vector of frozen integer class IDs 1 through 5')
    raw_edges = np.asarray(connectivity_edges)
    if raw_edges.size == 0:
        raw_edges = np.empty((0, 2), dtype=np.int64)
    if raw_edges.ndim != 2 or raw_edges.shape[1] != 2 or raw_edges.dtype.kind not in 'iu':
        raise ValueError('Connectivity must be an integer array of branch-ID pairs')
    if raw_edges.size and (raw_edges.min() < 1 or raw_edges.max() > len(source)):
        raise ValueError('Connectivity contains an unknown branch ID')
    root_array = np.asarray(list(retained_upper_ids))
    if root_array.ndim != 1 or root_array.dtype.kind not in 'iu' or not len(root_array):
        raise ValueError('Retained upper branch IDs must be nonempty integers')
    if root_array.min() < 1 or root_array.max() > len(source) or np.any(source[root_array-1] != 2):
        raise ValueError('Every retained upper branch must belong to original class 2')
    roots = set(map(int, root_array)); graph = nx.Graph()
    graph.add_nodes_from(range(1, len(source)+1)); graph.add_edges_from(raw_edges.tolist())
    upper_ids = set((np.flatnonzero(source == 2)+1).tolist())
    for component in nx.connected_components(graph.subgraph(upper_ids)):
        if roots.intersection(component) and not component.issubset(roots):
            raise ValueError('The upper filter must retain or discard complete original upper CCs')

    after_upper = source.astype(np.uint32, copy=True)
    removed_upper = sorted(upper_ids-roots)
    after_upper[np.asarray(removed_upper, dtype=np.int64)-1] = 5
    after_penetrating = after_upper.copy()
    penetrating_ids = (np.flatnonzero(source == 4)+1).tolist()
    components = sorted(nx.connected_components(graph.subgraph(penetrating_ids)), key=min)
    cc_lookup = np.zeros(len(source), np.uint32); cc_rows = []; supported = set()
    for cid, component in enumerate(components, 1):
        contacts = sorted(set().union(*(roots.intersection(graph[i]) for i in component)))
        ids = sorted(component); cc_lookup[np.asarray(ids)-1] = cid
        retained = bool(contacts)
        if retained:
            supported.update(component)
        else:
            after_penetrating[np.asarray(ids)-1] = 5
        cc_rows.append(dict(component_id=cid, branch_ids=ids, retained=retained, contacting_upper_branch_ids=contacts))
    if not keep_lower:
        after_penetrating[source == 3] = 5
    backbone = roots | supported
    final = after_penetrating.copy()
    touches_upper = np.zeros(len(source), bool); touches_penetrating = np.zeros(len(source), bool)
    for i in range(1, len(source)+1):
        touches_upper[i-1] = bool(roots.intersection(graph[i]))
        touches_penetrating[i-1] = bool(supported.intersection(graph[i]))
    residual = after_penetrating == 5
    transition = residual & (touches_upper | touches_penetrating)
    final[residual] = 1; final[transition] = 6
    assert np.all(final[source == 1] == 1)
    if keep_lower:
        assert np.array_equal(final[source == 3], source[source == 3])
    assert not np.any(final == 5)
    assert set((np.flatnonzero(final == 2)+1).tolist()) == roots
    assert set((np.flatnonzero(final == 4)+1).tolist()) == supported
    # An unsupported original penetrating CC cannot touch this supported backbone:
    # touching an anchor would retain it; touching retained class 4 would join its CC.
    assert not np.any(transition & (source == 4))
    return dict(initial_labels=source.astype(np.uint32, copy=True), after_upper_filter=after_upper,
        after_penetrating_filter=after_penetrating, final_labels=final,
        penetrating_cc_by_branch=cc_lookup, penetrating_components=cc_rows,
        retained_upper_ids=sorted(roots), discarded_upper_ids=removed_upper,
        retained_penetrating_ids=sorted(supported), transition_ids=(np.flatnonzero(transition)+1).tolist(),
        touches_retained_upper=touches_upper, touches_retained_penetrating=touches_penetrating,
        keep_lower=bool(keep_lower))


def morphology_context_labels(initial_labels, branch_endpoints, retained_upper_ids,
                              retained_penetrating_ids, *, lower_transition_anchors=False):
    """Keep selected original CCs, then promote individual upper--penetrating links.

    Upper and penetrating selections must contain whole original class-2/class-4
    components. They are selected by morphology outside this function. Original
    capillary and lower labels in the supplied input remain fixed. A caller may
    stage lower cleanup before calling this function. Rejected upper/penetrating branches
    and original class 5 form the residual pool.

    A connector is ONE residual branch with upper and selected penetrating contacts
    at opposite, distinct endpoints. Connectors are selected simultaneously using
    the initial retained sets, never recursively. Remaining residual branches
    touching upper or final penetrating (including connectors) become transition;
    ``lower_transition_anchors=True`` also permits direct contact with input class 3.
    Lower vessels never participate in connector promotion or penetrating selection.
    all other residual branches become capillary. Transitions never propagate.
    Branch IDs are one-based; branch_endpoints is an integer (N,2) node-ID array.
    """
    source = np.asarray(initial_labels)
    if (source.ndim != 1 or not len(source) or source.dtype.kind not in 'iu'
            or not np.all(np.isin(source, [1, 2, 3, 4, 5]))):
        raise ValueError('Expected frozen integer class IDs 1 through 5')
    endpoints = np.asarray(branch_endpoints)
    if (endpoints.shape != (len(source), 2) or endpoints.dtype.kind not in 'iu'
            or np.any(endpoints < 0)):
        raise ValueError('branch_endpoints must be a nonnegative integer (N,2) array')
    by_node = defaultdict(set)
    for bid, pair in enumerate(endpoints, 1):
        for node in pair:
            by_node[int(node)].add(bid)

    def selected_components(requested, category):
        values = np.asarray(list(requested))
        if values.ndim != 1 or (values.size and values.dtype.kind not in 'iu'):
            raise ValueError('Selected branch IDs must be a one-dimensional integer list')
        if values.size and (values.min() < 1 or values.max() > len(source)
                            or np.any(source[values-1] != category)):
            raise ValueError(f'Selected branches must belong to original class {category}')
        selected = set(map(int, values))
        eligible = set((np.flatnonzero(source == category)+1).tolist())
        union = nx.utils.UnionFind(eligible)
        for members in by_node.values():
            incident = members & eligible
            if incident:
                union.union(*incident)
        groups = defaultdict(set)
        for bid in eligible:
            groups[union[bid]].add(bid)
        components = sorted(groups.values(), key=min)
        for component in components:
            if selected & component and not component <= selected:
                raise ValueError(f'Selection must contain complete original class-{category} CCs')
        return selected, components

    upper, upper_components = selected_components(retained_upper_ids, 2)
    penetrating, penetrating_components = selected_components(retained_penetrating_ids, 4)
    after_upper = source.astype(np.uint32, copy=True)
    rejected_upper = sorted(set((np.flatnonzero(source == 2)+1).tolist())-upper)
    after_upper[np.asarray(rejected_upper, dtype=int)-1] = 5
    after_cc = after_upper.copy()
    rejected_penetrating = sorted(set((np.flatnonzero(source == 4)+1).tolist())-penetrating)
    after_cc[np.asarray(rejected_penetrating, dtype=int)-1] = 5

    def contacts(bid, selected):
        return [sorted((by_node[int(node)]-{bid}) & selected) for node in endpoints[bid-1]]

    residual_ids = (np.flatnonzero(after_cc == 5)+1).tolist()
    connectors, connector_details = set(), []
    same_junction_only = []
    for bid in residual_ids:
        upper_contacts = contacts(bid, upper)
        penetrating_contacts = contacts(bid, penetrating)
        opposite = (endpoints[bid-1, 0] != endpoints[bid-1, 1]
                    and ((upper_contacts[0] and penetrating_contacts[1])
                         or (upper_contacts[1] and penetrating_contacts[0])))
        if opposite:
            connectors.add(bid)
            connector_details.append(dict(branch_id=bid, endpoint_node_ids=endpoints[bid-1].tolist(),
                upper_contacts_by_endpoint=upper_contacts,
                penetrating_contacts_by_endpoint=penetrating_contacts))
        elif any(upper_contacts) and any(penetrating_contacts):
            same_junction_only.append(bid)
    after_connectors = after_cc.copy()
    after_connectors[np.asarray(sorted(connectors), dtype=int)-1] = 4
    final_penetrating = penetrating | connectors
    final = after_connectors.copy()
    touches_upper = np.zeros(len(source), bool)
    touches_penetrating = np.zeros(len(source), bool)
    lower = set((np.flatnonzero(source == 3)+1).tolist()) if lower_transition_anchors else set()
    touches_lower = np.zeros(len(source), bool)
    for bid in range(1, len(source)+1):
        touches_upper[bid-1] = any(contacts(bid, upper))
        touches_penetrating[bid-1] = any(contacts(bid, final_penetrating))
        if lower:
            touches_lower[bid-1] = any(contacts(bid, lower))
    residual = after_connectors == 5
    transitions = residual & (touches_upper | touches_penetrating | touches_lower)
    final[residual] = 1
    final[transitions] = 6
    cc_lookup = np.zeros(len(source), np.uint32)
    cc_records = []
    for cid, component in enumerate(penetrating_components, 1):
        cc_lookup[np.asarray(sorted(component))-1] = cid
        cc_records.append(dict(component_id=cid, branch_ids=sorted(component), retained=component <= penetrating))
    assert np.array_equal(final[source == 1], source[source == 1])
    assert np.array_equal(final[source == 3], source[source == 3])
    assert set((np.flatnonzero(final == 2)+1).tolist()) == upper
    assert set((np.flatnonzero(final == 4)+1).tolist()) == final_penetrating
    assert not np.any(final == 5)
    return dict(initial_labels=source.astype(np.uint32, copy=True), after_upper_filter=after_upper,
        after_penetrating_filter=after_cc, after_connector_promotion=after_connectors, final_labels=final,
        retained_upper_ids=sorted(upper), retained_penetrating_ids=sorted(penetrating),
        final_penetrating_ids=sorted(final_penetrating), discarded_upper_ids=rejected_upper,
        discarded_penetrating_ids=rejected_penetrating, connector_ids=sorted(connectors),
        connector_details=connector_details, same_junction_only_candidate_ids=same_junction_only,
        transition_ids=(np.flatnonzero(transitions)+1).tolist(),
        touches_retained_upper=touches_upper, touches_final_penetrating=touches_penetrating,
        touches_retained_lower=touches_lower, lower_transition_anchor_ids=sorted(lower),
        penetrating_cc_by_branch=cc_lookup, penetrating_components=cc_records,
        upper_component_count=len(upper_components))
