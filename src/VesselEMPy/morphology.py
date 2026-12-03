"""Experimental branch morphology and geometric grouping.

Extracted from the manuscript research drivers without changing their formulas.
Point/radius inputs to geometric_features are ZYX micrometers; branch_axes reads
the package's saved nanometer coordinates and converts them to micrometers.
Spatial grouping uses an explicitly supplied depth axis and describes geometric
candidates; it does not infer anatomical identity or blood-flow direction.
"""
from collections import Counter
import json
from pathlib import Path

import numpy as np

from .analysis_io import col


def quarter_vector(points, arc, reverse=False):
    if reverse:
        points = points[::-1]
        arc = arc[-1] - arc[::-1]
    target = .25 * arc[-1]
    j = int(np.clip(np.searchsorted(arc, target), 1, len(arc)-1))
    alpha = (target - arc[j-1]) / (arc[j] - arc[j-1])
    vector = points[j-1] + alpha * (points[j]-points[j-1]) - points[0]
    norm = np.linalg.norm(vector)
    return vector/norm if norm > 0 else np.full(3, np.nan)


def geometric_features(points, radii):
    step = np.linalg.norm(np.diff(points, axis=0), axis=1)
    arc = np.r_[0., np.cumsum(step)]
    length = float(arc[-1])
    chord_vec = points[-1]-points[0]
    chord = float(np.linalg.norm(chord_vec))
    mean = float(np.mean(radii))
    q25, q75 = np.quantile(radii, [.25, .75])
    first, last = radii[arc <= .25*length], radii[arc >= .75*length]
    weights = .5 * (np.r_[0., step] + np.r_[step, 0.])
    centre = np.average(points, axis=0, weights=weights)
    return dict(length_um=length, chord_um=chord,
                straightness=chord/length,
                tortuosity_path_over_chord=length/chord if chord > 0 else np.nan,
                radius_mean_um=mean, radius_median_um=float(np.median(radii)),
                radius_arc_mean_um=float(np.dot(weights, radii)/length),
                diameter_mean_um=2*mean,
                cylinder_volume_um3=float(np.pi*mean**2*length),
                radius_cv=float(np.std(radii)/mean),
                radius_iqr_fraction=float((q75-q25)/mean),
                end_radius_asymmetry=float(abs(first.mean()-last.mean())/mean),
                y_axis_alignment=abs(float(chord_vec[1]))/chord if chord > 0 else np.nan,
                local_z_um=float(centre[0]), local_y_um=float(centre[1]), local_x_um=float(centre[2]))


def standardize(x, fit_indices=None):
    part = x if fit_indices is None else x[fit_indices]
    med = np.nanmedian(part,axis=0)
    filled = np.where(np.isfinite(x),x,med)
    fit = filled if fit_indices is None else filled[fit_indices]
    mean,std = fit.mean(0),fit.std(0)
    std[std < 1e-12] = 1.
    return (filled-mean)/std,dict(imputation_median=med,mean=mean,std=std)


def internal_scores(x, labels):
    from sklearn.metrics import silhouette_score
    assigned = labels >= 0
    ids,counts = np.unique(labels[assigned],return_counts=True)
    score = None
    if len(ids)>1 and len(ids)<assigned.sum():
        score = float(silhouette_score(x[assigned],labels[assigned],
                      sample_size=min(1800,int(assigned.sum())),random_state=13))
    return dict(clusters=len(ids),assigned_fraction=float(assigned.mean()),
                sizes={str(k):int(v) for k,v in zip(ids,counts)},
                noise=int((~assigned).sum()),silhouette_in_original_features=score)


def tensor_coordinates(u):
    """Orthonormal coordinates of uu^T-I/3; antipodally symmetric."""
    z, y, x = u.T
    return np.column_stack([(z*z-y*y)/np.sqrt(2),
        (z*z+y*y-2*x*x)/np.sqrt(6), np.sqrt(2)*z*y,
        np.sqrt(2)*z*x, np.sqrt(2)*y*x])


def orientation_block(u, fit_indices=None):
    q = tensor_coordinates(u)
    part = q if fit_indices is None else q[fit_indices]
    center = part.mean(0)
    scale = np.sqrt(np.mean(np.sum((part-center)**2, axis=1)))
    if scale < 1e-12:
        raise ValueError('No orientation variability in the fitted volume')
    return (q-center)/scale, dict(center=center, common_scale=scale,
        normalization='one common scalar for all tensor components; total block variance 1')


def branch_axes(ids, run):
    """Measure chord/PCA axes of branch IDs in an explicit saved run."""
    run = Path(run)
    with np.load(run/'graph.npz', allow_pickle=False) as graph:
        vertices = graph['vertices']/1000.  # physical ZYX micrometers
    branches = json.loads((run/'branches.json').read_text())
    by_id = {int(b['id']): b for b in branches}
    chord, principal, coherence, chord_lengths, path_lengths, fallback = [],[],[],[],[],[]
    for bid in ids:
        pts = vertices[np.asarray(by_id[int(bid)]['nodes'],dtype=int)]
        seg = np.linalg.norm(np.diff(pts,axis=0),axis=1)
        w = np.r_[seg[0]/2,(seg[:-1]+seg[1:])/2,seg[-1]/2]
        center = np.sum(pts*w[:,None],axis=0)/w.sum()
        centered = pts-center
        cov = (centered*w[:,None]).T@centered/w.sum()
        eigval,eigvec = np.linalg.eigh(cov)
        v = eigvec[:,-1]
        delta = pts[-1]-pts[0]
        length = np.linalg.norm(delta)
        if length < 1e-10:
            fallback.append(int(bid)); delta = v
        else:
            delta /= length
        chord.append(delta); principal.append(v)
        coherence.append((eigval[-1]-eigval[-2])/max(eigval.sum(),1e-20))
        chord_lengths.append(length); path_lengths.append(seg.sum())
    return dict(chord_axis=np.asarray(chord),pca_axis=np.asarray(principal),
                pca_coherence=np.asarray(coherence),chord_um=np.asarray(chord_lengths),
                length_um=np.asarray(path_lengths),zero_chord_pca_fallback_ids=np.asarray(fallback,int))


def spatial_feature_matrix(rows):
    r = col(rows,'radius_median_um')
    return np.column_stack([np.log(r),np.log(col(rows,'length_um')),col(rows,'straightness'),
        np.log1p(col(rows,'radius_cv')),np.log1p(col(rows,'end_radius_asymmetry')),
        col(rows,'opening_angle_mean_deg')/180,col(rows,'continuation_angle_min_deg')/180,
        col(rows,'continuation_angle_max_deg')/180,np.log(col(rows,'radius_mean_um')/r),
        np.log1p(col(rows,'radius_iqr_fraction')),col(rows,'endpoint_degree_min'),
        col(rows,'endpoint_degree_max'),np.log(col(rows,'neighbor_radius_ratio_min')),
        np.log(col(rows,'neighbor_radius_ratio_max'))])


def spatial_hierarchy(x, eligible, radius, alignment, depth, seed=13, mixture='full',separate_trunks=False):
    from sklearn.mixture import GaussianMixture
    from sklearn.cluster import KMeans
    initialization = {}
    if mixture in ['tied_size_init','weighted_kmeans']:
        seed_labels = KMeans(n_clusters=2,n_init=30,random_state=13).fit_predict(np.log(radius[eligible,None]))
        initialization = dict(means_init=np.array([x[eligible][seed_labels==c].mean(0) for c in [0,1]]),
            weights_init=np.array([np.mean(seed_labels==c) for c in [0,1]]))
    if mixture=='weighted_kmeans':
        gm=KMeans(n_clusters=2,init=initialization['means_init'],n_init=1,max_iter=500,tol=1e-5,random_state=seed).fit(x[eligible])
    else:
        gm = GaussianMixture(n_components=2,covariance_type='tied' if initialization else 'full',n_init=1 if initialization else 5,
            reg_covar=.05 if initialization else 1e-4,max_iter=500,random_state=seed,**initialization).fit(x[eligible])
    component = gm.predict(x)
    med = [np.median(radius[eligible&(component==c)]) for c in [0,1]]
    nc = int(np.argmax(med))
    if mixture=='weighted_kmeans':
        from scipy.special import expit
        distance=gm.transform(x)
        probability=expit((distance[:,1-nc]**2-distance[:,nc]**2)/2)
        model_details=dict(kmeans_centers=gm.cluster_centers_,kmeans_inertia=float(gm.inertia_))
    else:
        probability = gm.predict_proba(x)[:,nc]
        model_details=dict(gmm_weights=gm.weights_,gmm_means=gm.means_,gmm_covariances=gm.covariances_)
    noncap = component == nc
    use = eligible & noncap
    # Conditional geometric subdivision: oblique/axial versus transverse size
    # modes, then two positions of the transverse mode along the chosen Y axis.
    raw = alignment[:,None] if separate_trunks else np.c_[np.log(radius),alignment]
    z,prep = standardize(raw,np.flatnonzero(use))
    orient_model = KMeans(n_clusters=2,n_init=30,random_state=seed).fit(z[use])
    orient = orient_model.predict(z)
    axial = int(np.argmax([np.mean(alignment[use&(orient==c)]) for c in [0,1]]))
    transverse = noncap & (orient!=axial)
    trunk_details = {}
    residual = np.zeros(len(x),bool)
    if separate_trunks:
        sizes = KMeans(n_clusters=2,n_init=30,random_state=seed).fit(np.log(radius[use,None]))
        large = sizes.predict(np.log(radius[:,None]))==int(np.argmax(sizes.cluster_centers_[:,0]))
        residual = transverse&~large
        transverse &= large
        trunk_details = dict(transverse_size_log_radius_centers=sizes.cluster_centers_[:,0],
            transverse_size_threshold_um=float(np.exp(sizes.cluster_centers_[:,0].mean())),
            direction_alignment_threshold=float(prep['mean'][0]+prep['std'][0]*orient_model.cluster_centers_[:,0].mean()))
    depth_use = eligible & transverse
    if depth_use.sum() < 2:
        raise ValueError('Too few noncapillary transverse candidates to fit upper/lower groups')
    dm = KMeans(n_clusters=2,n_init=30,random_state=seed).fit(depth[depth_use,None])
    low_y = int(np.argmin(dm.cluster_centers_[:,0]))
    depth_labels = dm.predict(depth[:,None])
    labels = np.ones(len(x),np.uint32)
    labels[transverse&(depth_labels==low_y)] = 2
    labels[transverse&(depth_labels!=low_y)] = 3
    labels[noncap&(orient==axial)] = 4
    labels[residual] = 5
    distances = orient_model.transform(z)
    orient_margin = np.abs(distances[:,0]-distances[:,1])/(distances.sum(1)+1e-12)
    details = dict(mixture=mixture,fit_converged=bool(getattr(gm,'converged_',gm.n_iter_<500)),iterations=int(gm.n_iter_),
        gmm_component_radius_medians_um=med,noncapillary_component=nc,
        **model_details,
        **trunk_details,
        orient_preprocess=prep,orient_centers_z=orient_model.cluster_centers_,axial_component=axial,
        transverse_depth_centers_um=dm.cluster_centers_[:,0],upper_depth_component=low_y,
        branch_counts=Counter(map(int,labels)),
        hierarchy='GMM2 on all selected features -> larger median-radius component; KMeans2 on log radius + absolute Y alignment within noncapillary candidates -> higher-alignment component is penetrating; KMeans2 on Y of transverse candidates -> upper/lower. All fits use geometry-qualified rows only.')
    if mixture=='weighted_kmeans':details['hierarchy']=details['hierarchy'].replace('GMM2 on all selected features','Size-prioritized KMeans2 on all selected features')
    if separate_trunks:
        details['subdivision']='Within noncapillary candidates, independent KMeans2 fits to absolute Y alignment and log radius. Axial -> penetrating candidate; thick transverse -> upper/lower KMeans2 by Y; other transverse -> residual noncapillary candidate. No connectivity merging or anatomical identity inference.'
    return labels,probability,orient_margin,details
