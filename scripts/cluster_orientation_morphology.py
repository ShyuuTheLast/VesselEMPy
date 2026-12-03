#!/usr/bin/env python3
"""Add undirected, rotation-invariant orientation to frozen morphometrics.

Fit accesses only geometry. Evaluation reads How's labels after the fit archive
has been frozen and hashed. Outputs are exploratory; production is untouched.
"""
from VesselEMPy.research_paths import research_path
from VesselEMPy.morphology import tensor_coordinates, orientation_block, branch_axes as _branch_axes
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import sys
import time

import numpy as np

from VesselEMPy.analysis_io import read_table, col, write_json
from VesselEMPy.analysis_io import table, sha
from VesselEMPy.morphology import standardize, internal_scores
from cluster_vessel_morphology import FEATURES

ROOT = Path(__file__).resolve().parents[1]
PAPER = research_path('paper')
RUN = research_path('shared') / 'pipeline-thinning/mouse_full_caliber'
BASE = PAPER/'analysis/unsupervised_morphology_2026-11-07'
INPUT = PAPER/'analysis/morphology_annotation_2026-11-07/branch_features.csv'
OUTPUT = PAPER/'analysis/orientation_clustering_2026-11-07'
VARIANTS = ['geometry8', 'orientation_only', 'geometry_orientation_w1',
            'geometry_orientation_w2', 'geometry_orientation_w4',
            'geometry_pca_orientation_w2', 'geometry_shuffled_orientation_w2']
TITLES = ['Geometry', 'Orientation only', 'Geometry + orientation (weight 1)',
          'Geometry + orientation (weight 2)', 'Geometry + orientation (weight 4)',
          'Geometry + PCA axis (weight 2)', 'Geometry + shuffled orientation']






def branch_axes(ids, run=None):
    """Compatibility wrapper retaining this experiment's default run."""
    return _branch_axes(ids, RUN if run is None else run)


def check_encoding():
    from scipy.spatial.distance import pdist
    rng = np.random.default_rng(13)
    u = rng.normal(size=(200,3)); u /= np.linalg.norm(u,axis=1)[:,None]
    rotation, _ = np.linalg.qr(rng.normal(size=(3,3)))
    q = tensor_coordinates(u)
    assert np.allclose(q,tensor_coordinates(-u),atol=1e-14)
    dots = u @ u.T
    dist2 = np.sum((q[:,None,:]-q[None,:,:])**2,axis=2)
    assert np.allclose(dist2,2*(1-dots*dots),atol=1e-13)
    b,_ = orientation_block(u); rb,_ = orientation_block(u@rotation)
    err = float(np.max(np.abs(pdist(b)-pdist(rb))))
    assert err < 1e-12
    assert np.isclose(np.sum(np.var(b,axis=0)),1.)
    p = rng.normal(size=(200,3)); d = rng.normal(size=(200,3))
    a = (p+d)-p; a /= np.linalg.norm(a,axis=1)[:,None]
    c = ((p+d)*71+35)-(p*71+35); c /= np.linalg.norm(c,axis=1)[:,None]
    assert np.allclose(tensor_coordinates(a),tensor_coordinates(c))
    return dict(axis_reversal=True,distance_formula=True,translation_and_uniform_scale=True,
                rigid_rotation_max_pair_distance_error=err,total_block_variance=1.)




def fit(args):
    from sklearn.cluster import KMeans, HDBSCAN
    from sklearn.mixture import GaussianMixture
    from sklearn.metrics import adjusted_rand_score
    from threadpoolctl import threadpool_limits
    sys.path.insert(0,str(ROOT/'.tools/analysis-highdim'))
    os.environ.setdefault('NUMBA_NUM_THREADS','2')
    os.environ.setdefault('NUMBA_CACHE_DIR',str(ROOT/'.tools/cache/numba-highdim'))
    import umap
    start = time.perf_counter()
    args.output.mkdir(parents=True,exist_ok=True)
    if (args.output/'orientation_fit.npz').exists():
        raise FileExistsError('Use a new output directory to preserve the frozen fit')
    plan = dict(primary='geometry8 + undirected endpoint-chord orientation, block variance 2',
        geometry_features=FEATURES[:8], orientation='five orthonormal coordinates of uu^T-I/3',
        orientation_distance_squared='2*(1-(u dot v)^2) before the one-scalar block normalization',
        normalization='Keep baseline per-volume z scores; center the tensor and normalize its TOTAL variance to 1, then multiply by sqrt(weight). Never standardize tensor columns separately.',
        orientation_weights=[1,2,4],weight_reason='2 is prespecified for the two angular degrees of freedom; 1 and 4 are sensitivities, not candidates selected using annotations',
        controls=['frozen geometry8 baseline','orientation only','arc-length-weighted PCA axis','shuffled orientation association','isotropic orientation-only null'],
        cohort='Reuse the same 13456 geometry-qualified branches; include branches without annotations',
        exclusions=['position/depth','caliber class','seed hops','neighbor-caliber ratios','human labels'],
        clustering='KMeans k=2..6, selected by silhouette in fitted feature space; two-component GMM diagnostic; HDBSCAN for baseline and primary in original/5D UMAP spaces',
        umap=dict(n_neighbors=15,min_dist=.1,n_components=2,random_state=13,n_epochs=300,n_jobs=1),
        density_umap=dict(n_neighbors=30,min_dist=0.,n_components=5,random_state=13,n_epochs=300,n_jobs=1),
        evaluation='Freeze/hash all fits first; overlay How labels and report cluster composition afterward. No cluster receives an anatomical name during fitting.',
        binary_diagnostic='Two-component KMeans/GMM only: larger measured median radius means noncapillary candidate. This is an explicit secondary assumption, fixed without labels.',
        limits='Cluster counts are graph branches, not independent biological vessels. UMAP can distort gaps/density. Silhouette values across feature sets are descriptive, not a shared biological objective.')
    write_json(args.output/'analysis_plan.json',plan)
    checks = check_encoding()
    base = np.load(BASE/'unsupervised.npz')
    old = np.load(BASE/'context_ablation.npz')
    old_result = json.loads((BASE/'context_ablation_fit.json').read_text())
    assert sha(BASE/'context_ablation.npz') == old_result['frozen_sha256']
    base_result = json.loads((BASE/'fit_results.json').read_text())
    assert sha(BASE/'unsupervised.npz') == base_result['frozen_unsupervised_sha256']
    ids = base['branch_ids']
    assert np.array_equal(ids,old['branch_ids'])
    x = base['feature_z'][:,:8]
    axes = branch_axes(ids)
    b,preprocess = orientation_block(axes['chord_axis'])
    pb,pca_preprocess = orientation_block(axes['pca_axis'])
    shuffled = np.random.default_rng(13).permutation(len(x))
    matrices = {'geometry8':x, 'orientation_only':b,
        'geometry_orientation_w1':np.c_[x,b],
        'geometry_orientation_w2':np.c_[x,np.sqrt(2)*b],
        'geometry_orientation_w4':np.c_[x,2*b],
        'geometry_pca_orientation_w2':np.c_[x,np.sqrt(2)*pb],
        'geometry_shuffled_orientation_w2':np.c_[x,np.sqrt(2)*b[shuffled]]}
    arrays = dict(branch_ids=ids,geometry_z=x,geometry_log=base['feature_log'][:,:8],
        orientation_block=b,pca_orientation_block=pb,shuffled_indices=shuffled,**axes)
    results = {}
    with threadpool_limits(limits=2):
        for name,values in matrices.items():
            clock = time.perf_counter(); scores = {}; models = {}
            for k in range(2,7):
                key = f'{name}_kmeans{k}'
                if name == 'geometry8':
                    labels = old[f'no_caliber_context_kmeans{k}']
                else:
                    models[k] = KMeans(n_clusters=k,n_init=20,random_state=13).fit(values)
                    labels = models[k].labels_
                arrays[key] = labels
                scores[f'kmeans{k}'] = internal_scores(values,labels)
            best = max(range(2,7),key=lambda k:scores[f'kmeans{k}']['silhouette_in_original_features'])
            arrays[f'{name}_kmeans_best'] = arrays[f'{name}_kmeans{best}']
            if name != 'orientation_only':
                if name == 'geometry8':
                    arrays[f'{name}_gmm2'] = old['no_caliber_context_gmm2']
                else:
                    gm = GaussianMixture(n_components=2,covariance_type='full',n_init=2,
                        reg_covar=1e-5,max_iter=300,random_state=13).fit(values)
                    arrays[f'{name}_gmm2'] = gm.predict(values)
                    scores['gmm_converged'] = bool(gm.converged_)
                scores['gmm2'] = internal_scores(values,arrays[f'{name}_gmm2'])
            if name in ['geometry8','geometry_orientation_w2']:
                if name == 'geometry8':
                    arrays[f'{name}_hdb_original'] = old['no_caliber_context_hdb_original']
                else:
                    arrays[f'{name}_hdb_original'] = HDBSCAN(min_cluster_size=int(np.ceil(.01*len(x))),min_samples=15,n_jobs=2).fit_predict(values)
                scores['hdb_original'] = internal_scores(values,arrays[f'{name}_hdb_original'])
            results[name] = dict(best_k=best,metrics=scores,clustering_seconds=time.perf_counter()-clock)
            print(json.dumps(dict(stage='clustering',variant=name,best_k=best,seconds=time.perf_counter()-clock)),flush=True)
        rng = np.random.default_rng(71)
        isotropic = rng.normal(size=(len(x),3)); isotropic /= np.linalg.norm(isotropic,axis=1)[:,None]
        ib,_ = orientation_block(isotropic)
        null_scores = {}
        for k in range(2,7):
            labels = KMeans(n_clusters=k,n_init=20,random_state=13).fit_predict(ib)
            null_scores[str(k)] = internal_scores(ib,labels)
        # Refit normalization on geometry-only subsamples, then predict all rows.
        stability = {}
        for name in ['orientation_only','geometry_orientation_w2']:
            stability[name] = []
            for seed in [17,29,71]:
                use = np.random.default_rng(seed).choice(len(x),int(.8*len(x)),replace=False)
                bx,_ = standardize(arrays['geometry_log'],use)
                ob,_ = orientation_block(axes['chord_axis'],use)
                values = ob if name == 'orientation_only' else np.c_[bx,np.sqrt(2)*ob]
                model = KMeans(n_clusters=results[name]['best_k'],n_init=20,random_state=13).fit(values[use])
                labels = model.predict(values)
                arrays[f'{name}_resample_{seed}'] = labels
                stability[name].append(dict(seed=seed,train_fraction=.8,ari=float(adjusted_rand_score(arrays[f'{name}_kmeans_best'],labels))))
        for name,values in matrices.items():
            clock = time.perf_counter()
            if name == 'geometry8':
                embedding = old['no_caliber_context_umap2']
            else:
                embedding = umap.UMAP(**plan['umap']).fit_transform(values)
            arrays[f'{name}_umap2'] = embedding
            results[name]['embedding_seconds'] = time.perf_counter()-clock
            print(json.dumps(dict(stage='umap2',variant=name,seconds=time.perf_counter()-clock)),flush=True)
        for name in ['geometry8','geometry_orientation_w2']:
            if name == 'geometry8':
                embedding = old['no_caliber_context_umap5']
                labels = old['no_caliber_context_hdb5']
            else:
                embedding = umap.UMAP(**plan['density_umap']).fit_transform(matrices[name])
                labels = HDBSCAN(min_cluster_size=int(np.ceil(.01*len(x))),min_samples=15,n_jobs=2).fit_predict(embedding)
            arrays[f'{name}_umap5'] = embedding
            arrays[f'{name}_hdb5'] = labels
            results[name]['metrics']['hdb5'] = internal_scores(matrices[name],labels)
        alt_plan = dict(plan['umap'],random_state=29)
        arrays['geometry_orientation_w2_umap2_seed29'] = umap.UMAP(**alt_plan).fit_transform(matrices['geometry_orientation_w2'])
    np.savez_compressed(args.output/'orientation_fit.npz',**arrays)
    scatter = axes['chord_axis'].T@axes['chord_axis']/len(x)
    eigval,eigvec = np.linalg.eigh(scatter)
    angle = np.degrees(np.arccos(np.clip(np.abs(np.sum(axes['chord_axis']*axes['pca_axis'],axis=1)),0,1)))
    write_json(args.output/'fit_results.json',dict(plan=plan,checks=checks,variants=results,
        orientation_preprocess=preprocess,pca_orientation_preprocess=pca_preprocess,
        orientation_scatter_eigenvalues=eigval,dominant_orientation_axis_zyx=eigvec[:,-1],
        chord_pca_angle_deg_quantiles=dict(zip(['p50','p90','p95','p99'],np.percentile(angle,[50,90,95,99]))),
        zero_chord_pca_fallback_ids=axes['zero_chord_pca_fallback_ids'],isotropic_orientation_null=null_scores,
        stability=stability,eligible=len(x),fit_seconds=time.perf_counter()-start,
        input_sha256={str(p):sha(p) for p in [BASE/'unsupervised.npz',BASE/'context_ablation.npz',RUN/'branches.json',RUN/'graph.npz',INPUT]},
        frozen_sha256=sha(args.output/'orientation_fit.npz'),script_sha256=sha(Path(__file__))))
    print(json.dumps(dict(stage='fit_complete',seconds=time.perf_counter()-start,eligible=len(x),checks=checks)),flush=True)


def evaluate(args):
    from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score, confusion_matrix
    from sklearn.metrics.cluster import contingency_matrix
    from scipy.optimize import linear_sum_assignment
    from scipy.spatial.distance import pdist
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    start = time.perf_counter()
    result = json.loads((args.output/'fit_results.json').read_text())
    frozen = sha(args.output/'orientation_fit.npz')
    assert frozen == result['frozen_sha256']
    assert sha(INPUT) == result['input_sha256'][str(INPUT)]
    a = np.load(args.output/'orientation_fit.npz')
    by_id = {int(r['branch_id']):r for r in read_table(INPUT)}
    rows = [by_id[int(b)] for b in a['branch_ids']]
    assert np.allclose(col(rows,'chord_um'),a['chord_um'],atol=1e-6)
    assert np.allclose(col(rows,'length_um'),a['length_um'],atol=1e-6)
    radius = col(rows,'radius_median_um'); length = col(rows,'length_um')
    group = np.asarray([r['annotation_group'] for r in rows])
    subtype = np.asarray([r['annotation_type'] for r in rows])
    known = np.isin(group,['capillary','major','transition_terminal'])
    y = (group != 'capillary').astype(int)
    alignment = np.abs(a['chord_axis'][:,1])
    membership = {}; display_colors = {}
    for name in VARIANTS:
        labels = a[f'{name}_kmeans_best']
        if name == 'orientation_only':
            display_colors[name] = {int(c):int(c) for c in np.unique(labels)}
            continue
        contingency = contingency_matrix(a['geometry8_kmeans_best'],labels)
        bi,ni = linear_sum_assignment(-contingency)
        display_colors[name] = {int(n):int(b) for b,n in zip(bi,ni)}
        membership[name] = dict(ari=float(adjusted_rand_score(a['geometry8_kmeans_best'],labels)),
            same_membership_after_id_matching=float(contingency[bi,ni].sum()/len(rows)),
            display_color_matches_baseline=display_colors[name])
    sample = np.random.default_rng(13).choice(len(rows),300,replace=False)
    rotation,_ = np.linalg.qr(np.random.default_rng(71).normal(size=(3,3)))
    rotated,_ = orientation_block(a['chord_axis']@rotation)
    actual_rotation_error = float(np.max(np.abs(pdist(a['orientation_block'][sample])-pdist(rotated[sample]))))
    assert actual_rotation_error < 1e-12
    colors = {'capillary':'#869aa6','major':'#bf3d45','transition_terminal':'#d39436',
              'pial_candidate':'#8569a4','mixed_noncapillary':'#558068','unknown':'#dedede'}
    friendly = {'capillary':'Capillary','major':'PA / AV / PCV','transition_terminal':'Transition / terminal',
                'pial_candidate':'Pial candidate','mixed_noncapillary':'Mixed noncapillary','unknown':'Unmatched'}
    profiles,comparisons,binaries = [],[],[]
    branch_outputs = [dict(branch_id=int(b),annotation_group=g,annotation_type=t,
        radius_median_um=float(r),y_alignment=float(ay)) for b,g,t,r,ay in zip(a['branch_ids'],group,subtype,radius,alignment)]
    for name in VARIANTS:
        kinds = ['kmeans_best'] + (['gmm2'] if name != 'orientation_only' else [])
        if name in ['geometry8','geometry_orientation_w2']: kinds += ['hdb_original','hdb5']
        for kind in kinds:
            labels = a[f'{name}_{kind}']
            valid = known & (labels >= 0)
            comparisons.append(dict(variant=name,method=kind,clusters=len(set(labels)-{-1}),
                annotated_assigned_fraction=float(valid.sum()/known.sum()),
                ami_anatomical_3groups=float(adjusted_mutual_info_score(group[valid],labels[valid])) if valid.any() else None,
                ari_anatomical_3groups=float(adjusted_rand_score(group[valid],labels[valid])) if valid.any() else None,
                ami_capillary_noncapillary=float(adjusted_mutual_info_score(y[valid],labels[valid])) if valid.any() else None))
            for cluster in np.unique(labels):
                mask = labels == cluster
                counts = Counter(group[mask])
                scat = a['chord_axis'][mask].T@a['chord_axis'][mask]/mask.sum()
                ev,vec = np.linalg.eigh(scat)
                c = dict(variant=name,method=kind,cluster=int(cluster),n=int(mask.sum()),
                    annotated_n=int((mask&known).sum()),median_radius_um=float(np.median(radius[mask])),
                    median_length_um=float(np.median(length[mask])),median_y_alignment=float(np.median(alignment[mask])),
                    median_straightness=float(np.median(col(rows,'straightness')[mask])),
                    orientation_concentration=float(ev[-1]),dominant_z=float(vec[0,-1]),dominant_y=float(vec[1,-1]),dominant_x=float(vec[2,-1]),
                    annotated_noncapillary_fraction=float(np.mean(y[mask&known])) if (mask&known).any() else None,
                    **{f'n_{g}':int(counts[g]) for g in colors})
                profiles.append(c)
            if kind == 'kmeans_best':
                for r,label in zip(branch_outputs,labels): r[f'{name}_cluster'] = int(label)
        if name != 'orientation_only':
            for method in ['kmeans2','gmm2']:
                labels = a[f'{name}_{method}']
                means = [np.median(radius[labels==c]) for c in [0,1]]
                candidate = (labels==np.argmax(means))
                tn,fp,fn,tp = confusion_matrix(y[known],candidate[known],labels=[0,1]).ravel()
                binaries.append(dict(variant=name,method=method,interpretation='larger-median-radius cluster = noncapillary candidate; not an anatomical cluster identity',
                    capillary_recall=float(tn/(tn+fp)),noncapillary_recall=float(tp/(tp+fn)),
                    balanced_accuracy=float(.5*(tn/(tn+fp)+tp/(tp+fn))),noncapillary_precision=float(tp/(tp+fp)),
                    tn=int(tn),fp=int(fp),fn=int(fn),tp=int(tp),
                    major_recall=float(candidate[group=='major'].mean()),transition_recall=float(candidate[group=='transition_terminal'].mean())))
    table(args.output/'cluster_profiles.csv',profiles)
    table(args.output/'annotation_comparison.csv',comparisons)
    table(args.output/'binary_diagnostic.csv',binaries)
    table(args.output/'branch_assignments.csv',branch_outputs)
    subtype_rows = []
    for name in ['geometry8','orientation_only','geometry_orientation_w2']:
        labs = a[f'{name}_kmeans_best']
        for c in np.unique(labs):
            for typ in np.unique(subtype):
                subtype_rows.append(dict(variant=name,cluster=int(c),annotation_type=typ,
                    count=int(((labs==c)&(subtype==typ)).sum()),
                    fraction_of_this_subtype=float(np.mean(labs[subtype==typ]==c))))
    table(args.output/'subtype_composition.csv',subtype_rows)
    ori_labels = a['orientation_only_kmeans_best']
    y_cluster = int(max(np.unique(ori_labels),key=lambda c:np.mean(alignment[ori_labels==c])))
    yc = ori_labels == y_cluster
    directional_observation = dict(cluster=y_cluster,criterion='largest mean absolute Y alignment, for post-fit interpretation only',
        median_y_alignment=float(np.median(alignment[yc])),all_branches=int(yc.sum()),
        annotated_branches=int((yc&known).sum()),
        capillary_fraction_among_annotated=float(np.mean(group[yc&known]=='capillary')),
        within_subtype_capture={t:float(np.mean(yc[subtype==t])) for t in ['PA','AV','PCV','capillary']},
        counts={t:int((yc&(subtype==t)).sum()) for t in ['PA','AV','PCV','capillary']})
    summary = dict(frozen_fit_sha256=frozen,eligible=len(rows),group_counts=Counter(group),
        common_annotated_cohort=int(known.sum()),comparisons=comparisons,binary_diagnostics=binaries,
        membership_vs_geometry=membership,y_oriented_cluster=directional_observation,
        actual_orientation_rotation_max_distance_error=actual_rotation_error,
        evaluation_script_sha256=sha(Path(__file__)),
        interpretation='All annotation associations are post-fit descriptive overlays. No fitting, feature weighting or k selection used annotations. No anatomical labels assigned to multi-cluster discoveries.',
        limitation='One volume, automatic annotation correspondence; graph branches correlated. Global Y alignment is a post-fit explanation, not a feature. Original-space cluster evidence is required in addition to UMAP appearance.')
    write_json(args.output/'evaluation.json',summary)

    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    order = np.random.default_rng(13).permutation(len(rows))
    cmap = plt.get_cmap('tab10')
    def clean(ax):
        ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel('UMAP 1'); ax.set_ylabel('UMAP 2')
    def save(fig,name):
        fig.savefig(args.output/(name+'.png'),dpi=180,bbox_inches='tight')
        fig.savefig(args.output/(name+'.pdf'),bbox_inches='tight'); plt.close(fig)
    def cluster_map(ax,name,embedding_key=None):
        emb = a[embedding_key or f'{name}_umap2']; labels = a[f'{name}_kmeans_best']
        palette = np.array([display_colors[name][int(c)] for c in labels])
        ax.scatter(emb[order,0],emb[order,1],c=palette[order],cmap=cmap,vmin=0,vmax=9,s=2,alpha=.5,rasterized=True)
        for c in np.unique(labels):
            pos = np.median(emb[labels==c],axis=0)
            ax.text(*pos,f'C{c}',weight='bold',ha='center',bbox=dict(facecolor='white',alpha=.7,edgecolor='none',pad=1.5))
        clean(ax)
    def annotation_map(ax,name):
        emb = a[f'{name}_umap2']
        for g in ['unknown','pial_candidate','mixed_noncapillary','capillary','transition_terminal','major']:
            use = group==g
            ax.scatter(emb[use,0],emb[use,1],s=2 if g in ['unknown','capillary'] else 5,
                c=colors[g],alpha=.25 if g=='unknown' else .6,rasterized=True)
        clean(ax)
    main = ['geometry8','geometry_orientation_w2','orientation_only']
    fig,axs = plt.subplots(2,3,figsize=(15,9))
    for j,name in enumerate(main):
        cluster_map(axs[0,j],name)
        k = result['variants'][name]['best_k']; score = result['variants'][name]['metrics'][f'kmeans{k}']['silhouette_in_original_features']
        axs[0,j].set_title(f'{TITLES[VARIANTS.index(name)]}\nk={k}; original-space silhouette {score:.3f}')
        annotation_map(axs[1,j],name)
        axs[1,j].set_title('How annotations overlaid after fitting')
    handles = [Line2D([0],[0],marker='o',linestyle='',color=colors[g],label=friendly[g]) for g in colors]
    fig.legend(handles=handles,loc='lower center',ncol=6,bbox_to_anchor=(.5,-.01))
    fig.suptitle('Undirected vessel orientation, without position or class-derived features\n13,456 identical branches; cluster IDs are local; geometry-cluster colors matched to baseline',fontsize=14)
    fig.tight_layout(rect=[0,.03,1,.94]); save(fig,'orientation_overview')

    sensitivity = ['geometry_orientation_w1','geometry_orientation_w2','geometry_orientation_w4','geometry_pca_orientation_w2','geometry_shuffled_orientation_w2']
    fig,axs = plt.subplots(2,5,figsize=(22,8))
    for j,name in enumerate(sensitivity):
        cluster_map(axs[0,j],name); annotation_map(axs[1,j],name)
        k = result['variants'][name]['best_k']
        axs[0,j].set_title(TITLES[VARIANTS.index(name)]+'\n'+f'k={k}')
    fig.legend(handles=handles,loc='lower center',ncol=6)
    fig.suptitle('Prespecified orientation-weight and definition controls; no selection using annotations',fontsize=14)
    fig.tight_layout(rect=[0,.04,1,.94]); save(fig,'orientation_sensitivity')

    primary = 'geometry_orientation_w2'; emb = a[primary+'_umap2']
    fig,axs = plt.subplots(1,3,figsize=(15,4.8))
    for ax,vals,title,clim in zip(axs,[np.log2(radius),alignment,a['pca_coherence']],
        ['Measured branch radius (log2 micrometers)','Alignment with volume Y (display only)','PCA axis coherence'],[(0,4),(0,1),(0,1)]):
        sc = ax.scatter(emb[order,0],emb[order,1],c=vals[order],s=3,cmap='viridis',vmin=clim[0],vmax=clim[1],rasterized=True)
        ax.set_title(title); clean(ax); fig.colorbar(sc,ax=ax,shrink=.8)
    fig.suptitle('Geometry + orientation: what varies across the map?');fig.tight_layout();save(fig,'orientation_feature_maps')

    fig,axs = plt.subplots(1,3,figsize=(15,4.8))
    bins = np.linspace(0,1,21)
    for g in ['capillary','major','transition_terminal']:
        axs[0].hist(alignment[group==g],bins=bins,density=True,histtype='step',lw=2,color=colors[g],label=friendly[g])
    axs[0].axhline(1,color='k',ls=':',label='Isotropic reference');axs[0].set_xlabel('|direction along Y|');axs[0].set_ylabel('Density');axs[0].legend(fontsize=8)
    axs[0].set_title('Anatomical groups, after fitting')
    for c in np.unique(a['orientation_only_kmeans_best']):
        axs[1].hist(alignment[a['orientation_only_kmeans_best']==c],bins=bins,density=True,histtype='step',lw=2,color=cmap(c),label=f'C{c}')
    axs[1].set_title('Orientation-only clusters');axs[1].set_xlabel('|direction along Y|');axs[1].legend()
    ks = np.arange(2,7)
    axs[2].plot(ks,[result['variants']['orientation_only']['metrics'][f'kmeans{k}']['silhouette_in_original_features'] for k in ks],'o-',label='Measured orientations')
    axs[2].plot(ks,[result['isotropic_orientation_null'][str(k)]['silhouette_in_original_features'] for k in ks],'o--',label='Isotropic orientations')
    axs[2].set_xlabel('KMeans clusters');axs[2].set_ylabel('Original-space silhouette');axs[2].legend();axs[2].set_title('Clustering can partition a continuum')
    fig.tight_layout();save(fig,'orientation_distributions')

    fig,axs = plt.subplots(1,3,figsize=(15,5))
    for ax,name in zip(axs,main):
        labs = a[f'{name}_kmeans_best']; cs = sorted(np.unique(labs),key=lambda c:display_colors[name][int(c)]); bottom = np.zeros(len(cs))
        for g in colors:
            h = np.array([np.mean(group[labs==c]==g) for c in cs])
            ax.bar(np.arange(len(cs)),h,bottom=bottom,color=colors[g],label=friendly[g]);bottom+=h
        ax.set_xticks(np.arange(len(cs)),[f'C{c}\nn={(labs==c).sum():,}' for c in cs]);ax.set_ylim(0,1);ax.set_ylabel('Fraction of all branches in cluster');ax.set_title(TITLES[VARIANTS.index(name)])
    fig.legend(handles=handles,loc='lower center',ncol=6);fig.tight_layout(rect=[0,.08,1,1]);save(fig,'orientation_cluster_composition')

    fig,axs = plt.subplots(1,2,figsize=(10,4.5))
    cluster_map(axs[0],primary);axs[0].set_title('UMAP seed 13')
    cluster_map(axs[1],primary,primary+'_umap2_seed29');axs[1].set_title('UMAP seed 29; same geometry-space clusters')
    fig.tight_layout();save(fig,'orientation_embedding_seed_control')
    assert sha(args.output/'orientation_fit.npz') == frozen
    print(json.dumps(dict(stage='evaluation_complete',seconds=time.perf_counter()-start,
        groups=Counter(group),comparisons=comparisons,binary_diagnostics=binaries)),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=['self-check','fit','evaluate'])
    parser.add_argument('--output',type=Path,default=OUTPUT)
    args = parser.parse_args()
    if args.mode == 'self-check': print(json.dumps(check_encoding()))
    elif args.mode == 'fit': fit(args)
    else: evaluate(args)


if __name__ == '__main__':
    main()
