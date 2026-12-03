#!/usr/bin/env python3
"""Exploratory geometry analysis against How's MICrONS anatomical annotations.

Reads the frozen graph and mask; never edits production results or defaults.
Features are computed only from our graph, radii and physical coordinates.
Reference labels enter descriptive statistics and explicitly supervised probes.
Run `measure`, then `analyse`, or `self-check`. No pandas dependency.
"""
from VesselEMPy.research_paths import research_path
from VesselEMPy.morphology import quarter_vector, geometric_features
from VesselEMPy.analysis_io import clean, write_json, read_table, col
import argparse
from collections import Counter, defaultdict, deque
import csv
import json
import os
from pathlib import Path
import resource
import time

import numpy as np

from compare_radius_methods import (LAYER_DIRS, OFFSET_XYZ, SPACING, ZONES,
                                   arc_indices, branch_geometry, dump,
                                   read_skeleton, sha, table)

SHARED = research_path('shared')
PAPER = research_path('paper')
SEED = 20261107
PRIMARY = {'PA', 'AV', 'PCV'}
TRANSITION = {'ACT', 'CVT', 'deepCVT', 'terminalPA', 'terminalAV', 'terminalPCV'}
GROUP_ORDER = ['capillary', 'major', 'transition_terminal']
CORE = ['radius_mean_um', 'length_um', 'straightness', 'opening_angle_mean_deg',
        'endpoint_degree_min', 'endpoint_degree_max']
NODE_CONTEXT = ['radius_median_um', 'radius_cv', 'radius_iqr_fraction',
                'end_radius_asymmetry', 'neighbor_radius_ratio_max',
                'neighbor_radius_ratio_min', 'large_seed_hops_3p5',
                'continuation_angle_min_deg', 'continuation_angle_max_deg']
GEOGRAPHY = ['y_axis_alignment', 'local_y_um']
DESCRIPTORS = ['radius_median_um', 'radius_mean_um', 'length_um', 'straightness',
               'opening_angle_mean_deg', 'radius_cv', 'radius_iqr_fraction',
               'end_radius_asymmetry', 'endpoint_degree_max',
               'neighbor_radius_ratio_max', 'neighbor_radius_ratio_min',
               'large_seed_hops_3p5', 'continuation_angle_min_deg',
               'y_axis_alignment', 'local_y_um']














def label_reference(branches, vertices, radius, args):
    import h5py
    from scipy.spatial import cKDTree
    clock = time.perf_counter()
    ref, _, attrs = read_skeleton(args.reference/'morphology_v7')
    tree = cKDTree(ref)
    bits = np.zeros(len(ref), np.uint16)
    for i, name in enumerate(LAYER_DIRS):
        p, _, _ = read_skeleton(args.reference/name)
        distance, ix = tree.query(p)
        assert np.all(distance < .01), name
        bits[ix] |= 1 << i
    capillary = attrs['BranchID'] >= 0
    assert not np.any(capillary & (bits > 0))
    labels = np.full(len(ref), -1, np.int8)
    labels[capillary], labels[bits > 0] = 0, 1
    node_ids = []
    for b in branches:
        nodes, points, arc = branch_geometry(b, vertices)
        node_ids.extend(nodes[arc_indices(arc, np.linspace(.1, .9, 16)*arc[-1])])
    node_ids = np.array(node_ids)
    our = vertices[node_ids]
    distance, nearest = tree.query(our[:, ::-1]+OFFSET_XYZ)
    target = (ref[nearest]-OFFSET_XYZ)[:, ::-1]
    candidate = (distance <= np.maximum(1500., radius[node_ids])) & (labels[nearest] >= 0)
    use = np.flatnonzero(candidate)
    steps = np.maximum(1, np.ceil(distance[use]/256).astype(int))
    inside = np.ones(len(use), bool)
    read_clock = time.perf_counter()
    with h5py.File(args.volume, 'r') as h5:
        volume = h5['main'][:]
        shape = np.array(volume.shape)
    read_seconds = time.perf_counter()-read_clock
    for j in range(int(steps.max())+1):
        fraction = np.minimum(j/steps, 1.)
        p = our[use] + fraction[:, None]*(target[use]-our[use])
        ix = np.rint(p/SPACING).astype(int)
        bounded = ((ix >= 0) & (ix < shape)).all(1)
        ix = np.clip(ix, 0, shape-1)
        inside &= bounded & (volume[tuple(ix.T)] != 0)
    del volume
    valid = np.zeros(len(node_ids), bool)
    valid[use[inside]] = True
    match = dict(node_ids=node_ids.reshape(-1, 16),
                 nearest_reference=nearest.reshape(-1, 16),
                 distance_nm=distance.reshape(-1, 16),
                 valid=valid.reshape(-1, 16),
                 reference_binary=labels[nearest].reshape(-1, 16),
                 reference_bits=bits[nearest].reshape(-1, 16),
                 reference_capillary_id=attrs['BranchID'][nearest].reshape(-1, 16))
    np.savez_compressed(args.output/'point_correspondence.npz', **match)
    rows = []
    for i, b in enumerate(branches):
        good = match['valid'][i]
        binary = match['reference_binary'][i]
        coverage = float(good.mean())
        purity = float(max(np.mean(binary[good] == 0), np.mean(binary[good] == 1))) if good.any() else 0.
        label = int(np.mean(binary[good]) >= .5) if coverage >= .8 and purity >= .9 else -1
        subtype, group, type_purity, capid = 'unknown', 'unknown', 0., -1
        if label == 0:
            subtype = group = 'capillary'
            type_purity = purity
            ids, counts = np.unique(match['reference_capillary_id'][i][good & (binary == 0)].astype(int), return_counts=True)
            capid = int(ids[np.argmax(counts)])
        elif label == 1:
            mb = match['reference_bits'][i][good & (binary == 1)]
            fractions = np.array([np.mean((mb & (1 << k)) > 0) for k in range(len(ZONES))])
            winners = np.flatnonzero(fractions >= .9)
            type_purity = float(fractions.max())
            subtype = ZONES[int(winners[0])] if len(winners) == 1 else 'mixed_noncapillary'
            if subtype in PRIMARY:
                group = 'major'
            elif subtype in TRANSITION:
                group = 'transition_terminal'
            elif subtype == 'pial_candidate':
                group = 'pial_candidate'
            else:
                # Mixed transition/terminal labels can still support that broader group.
                transbits = sum(1 << k for k, name in enumerate(ZONES) if name in TRANSITION)
                group = 'transition_terminal' if np.mean((mb & transbits) > 0) >= .9 else 'mixed_noncapillary'
        rows.append(dict(branch_id=b['id'], reference_binary=label,
                         annotation_group=group, annotation_type=subtype,
                         match_coverage=coverage, binary_purity=purity,
                         subtype_purity=type_purity, reference_capillary_id=capid,
                         match_median_distance_um=float(np.median(match['distance_nm'][i])/1000)))
    stats = dict(seconds=time.perf_counter()-clock, volume_read_seconds=read_seconds,
                 binary_counts=dict(Counter(r['reference_binary'] for r in rows)),
                 group_counts=dict(Counter(r['annotation_group'] for r in rows)),
                 subtype_counts=dict(Counter(r['annotation_type'] for r in rows)),
                 rule='16 arc positions (10-90%); distance <=max(1.5 um, local EDT radius); connecting path entirely inside unmodified LCC; >=80% coverage and >=90% binary purity. Subtype requires >=90% within matching noncapillary points.',
                 caveat='Automatic correspondence, not manual branch-to-branch validation. BBs/pial identity inferred and excluded from primary analysis.')
    return rows, match, stats


def measure(args):
    start = time.perf_counter()
    args.output.mkdir(parents=True, exist_ok=True)
    if (args.output/'branch_features.csv').exists():
        raise FileExistsError('Use a new output directory for measure')
    branches = json.loads((args.run/'branches.json').read_text())
    old = json.loads((args.run/'metrics.json').read_text())
    with np.load(args.run/'graph.npz') as g:
        vertices, edges, radius = g['vertices'], g['edges'], g['radius']
    assert [b['id'] for b in branches] == list(range(1, len(branches)+1))
    input_hash = {str(args.run/name): sha(args.run/name) for name in ['graph.npz', 'branches.json', 'metrics.json']}
    degree = np.bincount(edges.ravel(), minlength=len(vertices))
    assert int(np.sum(degree == 1)) == old['endpoints']
    assert int(np.sum(degree > 2)) == old['junctions']
    rows, incident = [], defaultdict(list)
    clock = time.perf_counter()
    for i, b in enumerate(branches):
        nodes = np.array(b['nodes'], int)
        p, r = vertices[nodes]/1000, radius[nodes]/1000
        f = geometric_features(p, r)
        arc = np.r_[0., np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
        assert np.isclose(f['length_um']*1000, b['length_nm'])
        assert np.isclose(f['radius_median_um']*1000, b['median_radius_nm'])
        f.update(branch_id=b['id'], node_count=len(nodes),
                 endpoint_degree_min=int(min(degree[nodes[0]], degree[nodes[-1]])),
                 endpoint_degree_max=int(max(degree[nodes[0]], degree[nodes[-1]])),
                 terminal_end_count=int(degree[nodes[0]] == 1)+int(degree[nodes[-1]] == 1),
                 original_large=int(b['caliber_class'] == 2))
        rows.append(f)
        for end, node in enumerate([nodes[0], nodes[-1]]):
            incident[int(node)].append((i, end, quarter_vector(p, arc, reverse=bool(end))))
    angle_rows, per_branch_angles, best_angles = [], defaultdict(list), defaultdict(list)
    neighbors = [set() for _ in branches]
    for node, arms in incident.items():
        for k, (i, end, vector) in enumerate(arms):
            angles_here = []
            for l, (j, other_end, other_vector) in enumerate(arms):
                if k == l or i == j:
                    continue
                angle = float(np.degrees(np.arccos(np.clip(np.dot(vector, other_vector), -1, 1))))
                if np.isfinite(angle):
                    per_branch_angles[i].append(angle)
                    angles_here.append(angle)
                    if k < l:
                        angle_rows.append(dict(node_id=node, branch_a=i+1, branch_b=j+1, opening_deg=angle))
                neighbors[i].add(j)
            if angles_here:
                best_angles[i].append(max(angles_here))
    means = col(rows, 'radius_mean_um')
    medians = col(rows, 'radius_median_um')
    hops = np.full(len(rows), -1, int)
    seeds = np.flatnonzero(medians > 3.5)
    hops[seeds] = 0
    queue = deque(seeds.tolist())
    while queue:
        i = queue.popleft()
        for j in neighbors[i]:
            if hops[j] < 0:
                hops[j] = hops[i]+1
                queue.append(j)
    for i, row in enumerate(rows):
        a = per_branch_angles[i]
        best = best_angles[i]
        other = means[list(neighbors[i])]
        row.update(opening_angle_mean_deg=float(np.mean(a)) if a else np.nan,
                   continuation_angle_min_deg=min(best) if best else np.nan,
                   continuation_angle_max_deg=max(best) if best else np.nan,
                   neighbor_radius_ratio_max=float(other.max()/means[i]) if len(other) else np.nan,
                   neighbor_radius_ratio_min=float(other.min()/means[i]) if len(other) else np.nan,
                   large_seed_hops_3p5=int(hops[i]))
    geometry_seconds = time.perf_counter()-clock
    total_length = sum(r['length_um'] for r in rows)
    assert np.isclose(total_length*1000, old['total_length_nm'])
    print(json.dumps(dict(stage='geometry', seconds=geometry_seconds, branches=len(rows))), flush=True)
    labels, match, match_stats = label_reference(branches, vertices, radius, args)
    for r, label in zip(rows, labels):
        assert r['branch_id'] == label['branch_id']
        r.update(label)
    table(args.output/'branch_features.csv', rows)
    table(args.output/'junction_opening_angles.csv', angle_rows)
    # Branch samples are an equal-arc-spacing diagnostic, not independent node replicates.
    node_rows = []
    for i, row in enumerate(rows):
        for k, node in enumerate(match['node_ids'][i]):
            node_rows.append(dict(branch_id=i+1, sample=k, node_id=int(node),
                                  radius_um=float(radius[node]/1000), degree=int(degree[node]),
                                  local_y_um=float(vertices[node, 1]/1000),
                                  annotation_group=row['annotation_group'], annotation_type=row['annotation_type'],
                                  correspondence_valid=int(match['valid'][i, k])))
    table(args.output/'node_samples.csv', node_rows)
    metric_audit = [
        dict(metric='branching point count', scope='network', before='saved in metrics.json', now=int((degree > 2).sum()), caveat='One connected volume; not a per-branch classifier feature.'),
        dict(metric='terminal point count', scope='network', before='saved in metrics.json', now=int((degree == 1).sum()), caveat='Raw endpoints include volume cuts. VesselExpress can exclude border endpoints; no cleanup applied here.'),
        dict(metric='branch point degree', scope='node', before='derivable from graph edges, not an explicit feature table', now='endpoint_degree_min/max + node_samples.degree', caveat='Graph neighborhood, sensitive to junction resolution.'),
        dict(metric='total vessel length', scope='network', before='saved in metrics.json', now=total_length, caveat='um; constant for the whole network.'),
        dict(metric='segment length', scope='branch', before='saved in branches.json', now='length_um', caveat='Our original degree-two paths; no branch merging or spline smoothing.'),
        dict(metric='tortuosity / straightness', scope='branch', before='not in current saved branch output', now='straightness + tortuosity_path_over_chord', caveat='Explicitly save chord/path and its reciprocal; naming conventions differ.'),
        dict(metric='diameter', scope='branch', before='node radii + branch median, not the VesselExpress mean diameter field', now='diameter_mean_um = 2*mean(node EDT radii)', caveat='EDT definition retained; same nearest-background discretization.'),
        dict(metric='segment volume', scope='branch', before='not in current saved branch output', now='cylinder_volume_um3 = pi*mean(radius)^2*length', caveat='Cylinder proxy, not per-branch segmentation voxel volume. Algebraically redundant with diameter and length.'),
        dict(metric='branching angle', scope='junction/branch', before='one-edge pairwise angles in metrics.json', now='opening angles using first 25% of each branch arc', caveat='Root-free outward pair angles; VesselExpress uses DFS/predecessor relations. Comparable geometry, not an exact directional reproduction.')]
    table(args.output/'vessel_express_metric_audit.csv', metric_audit)
    manifest = dict(created_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                    run=str(args.run), reference=str(args.reference), volume=str(args.volume),
                    input_sha256=input_hash, script_sha256=sha(Path(__file__)),
                    reference_sha256={name:sha(args.reference/name/'3') for name in ['morphology_v7']+LAYER_DIRS},
                    spacing_zyx_nm=SPACING, offset_xyz_nm=OFFSET_XYZ,
                    feature_seconds=geometry_seconds, matching=match_stats,
                    measurement_total_seconds=time.perf_counter()-start,
                    peak_rss_gib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**2,
                    slurm={k:os.getenv(k) for k in ['SLURM_JOB_ID','SLURM_CPUS_PER_TASK','SLURM_MEM_PER_NODE']},
                    network=dict(nodes=len(vertices), edges=len(edges), branches=len(branches),
                                 total_length_um=total_length, components=old['components']),
                    feature_notes=['No anatomical labels used to calculate features.',
                                   'Angle vectors interpolate to 25% physical arc length; outward opening, no flow direction inferred.',
                                   'local_y_um is a coordinate proxy for cortical depth, not distance to a reconstructed pial surface.',
                                   'Graph hops are to radius>3.5 um seeds; derived from our radius, not annotated roots.',
                                   'Reference node samples within a branch are correlated and are not counted as independent examples.'])
    write_json(args.output/'manifest.json', manifest)
    print(json.dumps(clean(manifest)), flush=True)


def metric_scores(y, p):
    from sklearn.metrics import roc_auc_score, average_precision_score, confusion_matrix
    pred = p >= .5
    c = confusion_matrix(y, pred, labels=[0, 1])
    return dict(n=len(y), capillary_n=int(np.sum(y == 0)), noncapillary_n=int(np.sum(y == 1)),
                roc_auc=float(roc_auc_score(y, p)), average_precision=float(average_precision_score(y, p)),
                capillary_recall=float(c[0, 0]/c[0].sum()),
                noncapillary_recall=float(c[1, 1]/c[1].sum()),
                balanced_accuracy=float(.5*(c[0,0]/c[0].sum()+c[1,1]/c[1].sum())),
                confusion_counts=c.tolist())


def radius_matched_pairs(rows, positive, log_caliper=.1):
    """One-to-one radius match; each capillary used once, <=10.5% ratio difference."""
    group = col(rows, 'annotation_group', object)
    radius = col(rows, 'radius_median_um')
    pos = np.flatnonzero(np.isin(group, positive) & (radius <= 3.5))
    available = set(np.flatnonzero(group == 'capillary').tolist())
    rng = np.random.default_rng(SEED)
    pos = rng.permutation(pos)
    pairs = []
    # Deterministic order and tie breaking. This is a descriptive matching control,
    # not independent anatomical sampling or a causal estimate.
    for i in pos:
        candidates = np.array(sorted(available), int)
        if not len(candidates):
            break
        delta = np.abs(np.log(radius[candidates]/radius[i]))
        at = int(np.argmin(delta))
        if delta[at] <= log_caliper:
            j = int(candidates[at])
            available.remove(j)
            pairs.append((int(i), j))
    return pairs


def descriptive(rows, output):
    from sklearn.metrics import roc_auc_score
    summary, effects, pairs_out = [], [], []
    group = col(rows, 'annotation_group', object)
    subtype = col(rows, 'annotation_type', object)
    for grouping, values in [('group', group), ('subtype', subtype)]:
        for name in sorted(set(values)):
            if name in ['unknown', 'mixed_noncapillary', 'pial_candidate']:
                continue
            selected = values == name
            for feature in DESCRIPTORS:
                x = col(rows, feature)[selected]
                x = x[np.isfinite(x)]
                if len(x):
                    q = np.quantile(x, [.1, .25, .5, .75, .9])
                    summary.append(dict(grouping=grouping, group=name, feature=feature, n=len(x),
                                        p10=q[0], p25=q[1], median=q[2], p75=q[3], p90=q[4]))
    for comparison, positive in [('major_vs_capillary', ['major']),
                                 ('transition_vs_capillary', ['transition_terminal']),
                                 ('all_noncap_vs_capillary', ['major','transition_terminal'])]:
        pairs = radius_matched_pairs(rows, positive)
        for i, j in pairs:
            pairs_out.append(dict(comparison=comparison, noncapillary_branch_id=rows[i]['branch_id'],
                                  capillary_branch_id=rows[j]['branch_id'],
                                  noncapillary_radius_um=rows[i]['radius_median_um'],
                                  capillary_radius_um=rows[j]['radius_median_um']))
        matched_ix = np.array([i for pair in pairs for i in pair], int)
        for scope, ix in [('all_radii', np.flatnonzero((group == 'capillary') | np.isin(group, positive))),
                          ('both_radius_le_3p5', np.flatnonzero(((group == 'capillary') | np.isin(group, positive)) & (col(rows,'radius_median_um') <= 3.5))),
                          ('radius_matched_le_3p5', matched_ix)]:
            y = np.isin(group[ix], positive).astype(int)
            for feature in DESCRIPTORS:
                x = col(rows, feature)[ix]
                valid = np.isfinite(x)
                a, b = x[valid & (y == 0)], x[valid & (y == 1)]
                auc = roc_auc_score(y[valid], x[valid])
                effects.append(dict(comparison=comparison, scope=scope, feature=feature,
                                    capillary_n=len(a), noncapillary_n=len(b),
                                    capillary_median=float(np.median(a)), noncapillary_median=float(np.median(b)),
                                    auc_increasing=float(auc), separation_auc=float(max(auc, 1-auc)),
                                    direction='higher_in_noncapillary' if auc >= .5 else 'lower_in_noncapillary'))
    table(output/'distribution_quantiles.csv', summary)
    table(output/'univariate_effects.csv', effects)
    table(output/'radius_matched_pairs.csv', pairs_out)
    return summary, effects


def predictive_probe(rows, output, quality_only=False):
    """Fixed-model diagnostic with held-out cortical columns, no hyperparameter search."""
    from scipy.spatial import cKDTree
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.model_selection import StratifiedGroupKFold
    from threadpoolctl import threadpool_limits
    records, predictions, fold_records = [], [], []
    feature_sets = {'median_radius_only': ['radius_median_um'],
                    'mean_radius_only': ['radius_mean_um'],
                    'core_geometry_without_radius': [k for k in CORE if k != 'radius_mean_um'],
                    'radius_plus_core_geometry': CORE,
                    'radius_geometry_node_context': CORE+NODE_CONTEXT,
                    'radius_geometry_context_orientation': CORE+NODE_CONTEXT+['y_axis_alignment'],
                    'radius_geometry_context_depth': CORE+NODE_CONTEXT+['local_y_um'],
                    'radius_geometry_context_position': CORE+NODE_CONTEXT+GEOGRAPHY}
    tasks = [('major_vs_capillary', ['major']),
             ('all_noncap_vs_capillary', ['major','transition_terminal'])]
    if quality_only:
        tasks = tasks[:1]
        feature_sets = {k:feature_sets[k] for k in ['median_radius_only', 'radius_geometry_node_context',
                        'radius_geometry_context_orientation', 'radius_geometry_context_position']}
    for task, positives in tasks:
        subset = [r for r in rows if r['annotation_group'] == 'capillary' or r['annotation_group'] in positives]
        y = np.array([int(r['annotation_group'] in positives) for r in subset])
        xyz = np.array([[r['local_x_um'], r['local_y_um'], r['local_z_um']] for r in subset])
        # 6 x 4 XZ columns span the full Y direction, so neighboring depths
        # from the same cortical column cannot enter different folds.
        xbin = np.clip((xyz[:,0]/(5144*.256)*6).astype(int), 0, 5)
        zbin = np.clip((xyz[:,2]/(624*1.28)*4).astype(int), 0, 3)
        spatial_group = xbin+6*zbin
        splitter = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
        oof = {name:np.full(len(y), np.nan) for name in feature_sets}
        fold_id = np.full(len(y), -1, int)
        capid = col(subset, 'reference_capillary_id', int)
        for fold, (train, test) in enumerate(splitter.split(xyz, y, groups=spatial_group)):
            # Remove remaining near-border neighbors, and shared reference capillary
            # fragments even if their centroids cross a column boundary.
            nearest = cKDTree(xyz[test]).query(xyz[train])[0]
            test_capids = set(capid[test][capid[test] >= 0])
            cap_overlap = np.array([capid[i] in test_capids and capid[i] >= 0 for i in train])
            keep = (nearest >= 20.) & ~cap_overlap
            train = train[keep]
            fold_id[test] = fold
            fold_records.append(dict(task=task, fold=fold, train_n=len(train), test_n=len(test),
                                     train_noncapillary=int(y[train].sum()), test_noncapillary=int(y[test].sum()),
                                     removed_near_boundary_or_same_reference=int((~keep).sum()),
                                     test_spatial_groups=sorted(set(spatial_group[test].tolist()))))
            weights = np.where(y[train] == 1, .5*len(train)/sum(y[train] == 1),
                               .5*len(train)/sum(y[train] == 0))
            for name, features in feature_sets.items():
                x = np.array([[r[f] for f in features] for r in subset], float)
                model = HistGradientBoostingClassifier(max_iter=120, max_leaf_nodes=7,
                                                       learning_rate=.06, min_samples_leaf=35,
                                                       l2_regularization=2., early_stopping=False,
                                                       random_state=SEED)
                with threadpool_limits(limits=2):
                    model.fit(x[train], y[train], sample_weight=weights)
                    p = model.predict_proba(x[test])[:,1]
                oof[name][test] = p
                records.append(dict(task=task, scope='fold', fold=fold, feature_set=name,
                                    **metric_scores(y[test], p)))
        med = col(subset, 'radius_median_um')
        for name, values in [('fixed_radius_3p5', (med > 3.5).astype(float)),
                             ('original_kmeans', col(subset, 'original_large'))]:
            # The AUC of binary predictions is not a ranking comparison; omit it.
            scores = metric_scores(y, values)
            scores['roc_auc'] = scores['average_precision'] = None
            records.append(dict(task=task, scope='pooled_oof', fold=-1, feature_set=name, **scores))
        for name, p in oof.items():
            assert np.all(np.isfinite(p))
            records.append(dict(task=task, scope='pooled_oof', fold=-1, feature_set=name, **metric_scores(y, p)))
            small = med <= 3.5
            records.append(dict(task=task, scope='pooled_oof_radius_le_3p5', fold=-1, feature_set=name, **metric_scores(y[small], p[small])))
        for i, r in enumerate(subset):
            predictions.append(dict(task=task, branch_id=int(r['branch_id']), fold=int(fold_id[i]),
                                    spatial_group=int(spatial_group[i]), reference_noncapillary=int(y[i]),
                                    **{name:float(p[i]) for name,p in oof.items()}))
    table(output/'heldout_predictions.csv', predictions)
    # CSV has scalar metrics; JSON preserves confusion matrices and fold metadata.
    table(output/'heldout_scores.csv', [{k:v for k,v in r.items() if k != 'confusion_counts'} for r in records])
    write_json(output/'heldout_scores.json', dict(scores=records, folds=fold_records,
               features=feature_sets, model='HistGradientBoosting:120 iterations,7 leaves,lr=.06,min_leaf=35,L2=2, balanced training weights, no tuning.',
               split='5-fold stratified grouping of 24 fixed XZ columns spanning full Y, plus 20 um centroid exclusion and shared-reference-capillary-ID exclusion.',
               caveats=['Supervised diagnostic: human labels are used to train these probes, never to generate their input features.',
                        'One volume only. Spatial holdout is not independent-animal validation. Same biological major vessel may extend across columns.',
                        'Derived radius context and anatomy/geography may generalize poorly to another tissue or acquisition.',
                        'Automatic label transfer and branch definition mismatch remain possible sources of error.',
                        '0.5 threshold with balanced training weights is a diagnostic operating point, not calibrated probabilities.']))
    return records


def plots(rows, effects, scores, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from sklearn.decomposition import PCA
    from sklearn.impute import SimpleImputer
    from sklearn.preprocessing import StandardScaler
    plt.rcParams.update({'font.size':10, 'axes.spines.top':False, 'axes.spines.right':False})
    colors = {'capillary':'#3976a8', 'major':'#cb5b30', 'transition_terminal':'#7b5ba7'}
    names = {'capillary':'Capillary', 'major':'PA / AV / PCV', 'transition_terminal':'Transition / terminal'}
    group = col(rows, 'annotation_group', object)
    choices = [('radius_median_um','Median EDT radius (µm)',False),
               ('length_um','Branch length (µm)',True),
               ('straightness','Straightness: chord / path',False),
               ('opening_angle_mean_deg','Mean junction opening angle (°)',False),
               ('radius_cv','Within-branch radius CV',False),
               ('large_seed_hops_3p5','Graph hops to radius >3.5 µm',False),
               ('y_axis_alignment','Alignment with Y axis: |Δy| / chord',False),
               ('local_y_um','Local Y coordinate (µm)',False)]
    fig, axes = plt.subplots(2,4,figsize=(15,7),layout='constrained')
    for ax, (feature,label,log) in zip(axes.flat,choices):
        for g in GROUP_ORDER:
            x = col(rows, feature)[group == g]
            x = np.sort(x[np.isfinite(x)])
            ax.plot(x, np.arange(1,len(x)+1)/len(x),color=colors[g],label=f'{names[g]} (n={len(x):,})',lw=1.8)
        if log:
            ax.set_xscale('log')
        if feature == 'radius_median_um':
            ax.axvline(3.5,color='#777',ls='--',lw=1)
            ax.set_xlim(0,12)
        if feature == 'radius_cv':
            ax.set_xlim(0,1)
        ax.set_xlabel(label)
        ax.set_ylabel('Cumulative fraction of branches')
        ax.grid(alpha=.15)
    axes[0,0].legend(fontsize=8,loc='lower right')
    fig.suptitle('Our measurements grouped by How’s anatomical labels\nOne MICrONS volume; automatic correspondence; pial/mixed/unknown excluded',fontsize=14)
    for ext in ['png','pdf']:
        fig.savefig(output/f'distributions.{ext}',dpi=180)
    plt.close(fig)

    selected = [e for e in effects if e['comparison']=='major_vs_capillary' and e['scope']=='radius_matched_le_3p5']
    selected.sort(key=lambda e:e['separation_auc'])
    selected = [e for e in selected if e['feature'] != 'radius_median_um']
    fig, ax = plt.subplots(figsize=(10,7),layout='constrained')
    ax.barh([e['feature'] for e in selected],[e['separation_auc']-.5 for e in selected],left=.5,color='#357a86')
    ax.set_xlim(.5,1)
    ax.set_xlabel('Univariate separation AUC (direction chosen descriptively; 0.5 = overlap)')
    for i,e in enumerate(selected):
        ax.text(e['separation_auc']+.005,i,'↑' if e['auc_increasing']>=.5 else '↓',va='center')
    ax.set_title(f'Major branches vs capillaries after one-to-one radius matching\nBoth radius ≤3.5 µm; {selected[0]["noncapillary_n"]} pairs; arrows show major-vessel direction')
    for ext in ['png','pdf']:
        fig.savefig(output/f'radius_controlled_patterns.{ext}',dpi=180)
    plt.close(fig)

    use = np.isin(group,GROUP_ORDER)
    x = np.array([[r[f] for f in CORE+NODE_CONTEXT] for r in rows])[use]
    # Positive skewed quantities get log1p; PCA itself never sees labels.
    for j,f in enumerate(CORE+NODE_CONTEXT):
        if f in ['radius_mean_um','length_um','radius_median_um','neighbor_radius_ratio_max','neighbor_radius_ratio_min','large_seed_hops_3p5']:
            x[:,j] = np.log1p(x[:,j])
    x = StandardScaler().fit_transform(SimpleImputer(strategy='median').fit_transform(x))
    pca = PCA(n_components=2,random_state=SEED)
    z = pca.fit_transform(x)
    table(output/'pca_scores.csv',[dict(branch_id=int(r['branch_id']),pc1=float(z[i,0]),pc2=float(z[i,1]),annotation_group=r['annotation_group']) for i,r in enumerate(np.array(rows,object)[use])])
    write_json(output/'pca_metadata.json',dict(features=CORE+NODE_CONTEXT,explained_variance_ratio=pca.explained_variance_ratio_,loadings=pca.components_,note='Unsupervised PCA; annotations only color the plot. Standardized feature display, not classification.'))
    fig,ax = plt.subplots(figsize=(8,6),layout='constrained')
    for g in GROUP_ORDER:
        m = group[use] == g
        ax.scatter(z[m,0],z[m,1],s=7,alpha=.25 if g=='capillary' else .5,c=colors[g],label=names[g],rasterized=True)
    ax.set(xlim=np.quantile(z[:,0],[.002,.998]),ylim=np.quantile(z[:,1],[.002,.998]),
           xlabel=f'PC1 ({pca.explained_variance_ratio_[0]:.1%})',ylabel=f'PC2 ({pca.explained_variance_ratio_[1]:.1%})',
           title='Geometry and node/context features: unsupervised PCA\nLabels shown only after projection; tails clipped for display')
    ax.legend()
    for ext in ['png','pdf']:
        fig.savefig(output/f'morphology_pca.{ext}',dpi=180)
    plt.close(fig)

    fig,axes = plt.subplots(1,2,figsize=(14,6),layout='constrained')
    fs = ['median_radius_only','mean_radius_only','core_geometry_without_radius','radius_plus_core_geometry','radius_geometry_node_context','radius_geometry_context_orientation','radius_geometry_context_depth','radius_geometry_context_position']
    display = ['Median radius','Mean radius','Geometry without radius','Radius + core geometry','+ node / graph context','+ orientation only','+ Y position only','+ orientation and Y position']
    for ax,task in zip(axes,['major_vs_capillary','all_noncap_vs_capillary']):
        values = [next(r['roc_auc'] for r in scores if r['task']==task and r['scope']=='pooled_oof' and r['feature_set']==f) for f in fs]
        ax.barh(display,values,color=['#999','#999','#7996b8','#3976a8','#357a86','#855ca4','#855ca4','#855ca4'])
        ax.invert_yaxis()
        ax.set_xlim(.5,1)
        ax.set_title(task.replace('_',' '))
        ax.set_xlabel('ROC AUC: pooled held-out predictions')
        for k,v in enumerate(values):ax.text(v+.006,k,f'{v:.3f}',va='center')
    fig.suptitle('Exploratory label-trained probes — 5 spatially grouped folds\nSingle volume; boundary / reference-ID exclusions; no model tuning',fontsize=13)
    for ext in ['png','pdf']:
        fig.savefig(output/f'heldout_feature_comparison.{ext}',dpi=180)
    plt.close(fig)

    # The horizontal deep PCVs differ from penetrating PA/AV anatomy; make
    # that visible rather than implying all major vessels have the same direction.
    types = ['capillary','PA','AV','PCV','ACT','CVT','deepCVT','terminalPA','terminalAV','terminalPCV']
    subtype = col(rows,'annotation_type',object)
    fig,axes = plt.subplots(1,2,figsize=(12,6),layout='constrained')
    for ax,feature,label in zip(axes,['y_axis_alignment','local_y_um'],
                                ['Alignment with Y axis: |Δy| / chord','Local Y coordinate (µm)']):
        data = [col(rows,feature)[subtype == t] for t in types]
        data = [d[np.isfinite(d)] for d in data]
        ax.boxplot(data,orientation='horizontal',tick_labels=[f'{t} (n={len(d)})' for t,d in zip(types,data)],
                   showfliers=False,whis=(10,90))
        ax.invert_yaxis()
        ax.set_xlabel(label)
        ax.grid(axis='x',alpha=.15)
    fig.suptitle('Direction and position by anatomical subtype\nBoxes: 25–75%; whiskers: 10–90%; Y is a depth proxy, not a reconstructed pial distance',fontsize=13)
    for ext in ['png','pdf']:
        fig.savefig(output/f'subtype_orientation_position.{ext}',dpi=180)
    plt.close(fig)


def analyse(args):
    start = time.perf_counter()
    rows = read_table(args.output/'branch_features.csv')
    distributions,effects = descriptive(rows,args.output)
    print(json.dumps(dict(stage='descriptive',seconds=time.perf_counter()-start)),flush=True)
    scores = predictive_probe(rows,args.output)
    plots(rows,effects,scores,args.output)
    quality_dir = args.output/'length8um_sensitivity'
    quality_dir.mkdir(exist_ok=True)
    quality = [r for r in rows if r['length_um'] >= 8 and r['node_count'] >= 5]
    _, quality_effects = descriptive(quality,quality_dir)
    quality_scores = predictive_probe(quality,quality_dir,quality_only=True)
    write_json(quality_dir/'summary.json',dict(rule='Our branch length >=8 um and >=5 skeleton nodes; no topology edits.',
               group_counts=dict(Counter(r['annotation_group'] for r in quality)),
               major_radius_matched_effects=[r for r in quality_effects if r['comparison']=='major_vs_capillary' and r['scope']=='radius_matched_le_3p5'],
               heldout_scores=[r for r in quality_scores if r['scope']=='pooled_oof']))
    manifest = json.loads((args.output/'manifest.json').read_text())
    unchanged = {p:sha(Path(p)) == checksum for p,checksum in manifest['input_sha256'].items()}
    assert all(unchanged.values())
    summary = dict(analysis_seconds=time.perf_counter()-start,
                   groups=dict(Counter(r['annotation_group'] for r in rows)),
                   major_radius_matched_effects=[r for r in effects if r['comparison']=='major_vs_capillary' and r['scope']=='radius_matched_le_3p5'],
                   heldout_scores=[r for r in scores if r['scope']=='pooled_oof'],
                   inputs_unchanged=unchanged, script_sha256=sha(Path(__file__)))
    write_json(args.output/'summary.json',summary)
    print(json.dumps(clean(summary)),flush=True)


def self_check(args):
    p = np.array([[0.,0.,0.],[0.,1.,0.],[0.,2.,0.],[0.,4.,0.]])
    f = geometric_features(p,np.full(4,2.))
    assert f['length_um']==f['chord_um']==4
    assert f['straightness']==f['tortuosity_path_over_chord']==1
    assert f['diameter_mean_um']==4 and np.isclose(f['cylinder_volume_um3'],16*np.pi)
    assert f['radius_cv']==0 and f['y_axis_alignment']==1
    arc = np.array([0.,1.,2.,4.])
    assert np.allclose(quarter_vector(p,arc),[0,1,0])
    assert np.allclose(quarter_vector(p,arc,True),[0,-1,0])
    bent = np.array([[0.,0.,0.],[1.,0.,0.],[1.,1.,0.]])
    f2 = geometric_features(bent,np.ones(3))
    assert np.isclose(f2['straightness'],np.sqrt(2)/2)
    vx = quarter_vector(bent,np.array([0.,1.,2.]))
    vy = quarter_vector(p,arc)
    assert np.isclose(np.degrees(np.arccos(np.dot(vx,vy))),90.)
    # An angle averaged over a quarter of a branch should not be its first edge.
    curve = np.array([[0.,0.,0.],[1.,0.,0.],[1.,3.,0.],[7.,3.,0.]])
    v = quarter_vector(curve,np.array([0.,1.,4.,10.]))
    assert np.allclose(v,np.array([1.,1.5,0.])/np.sqrt(3.25))
    print(json.dumps(dict(straight_and_bent_geometry=True,diameter_and_cylinder_units=True,
                          interpolated_quarter_arc_angles=True)),flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['measure','analyse','self-check'])
    p.add_argument('--run',type=Path,default=SHARED/'pipeline-thinning/mouse_full_caliber')
    p.add_argument('--reference',type=Path,default=PAPER/'javier_annotations')
    p.add_argument('--volume',type=Path,default=SHARED/'mouse-full/mouse_full_lcc.h5')
    p.add_argument('--output',type=Path,default=PAPER/'analysis/morphology_annotation_2026-11-07')
    args = p.parse_args()
    {'measure':measure,'analyse':analyse,'self-check':self_check}[args.mode](args)


if __name__ == '__main__':
    main()
