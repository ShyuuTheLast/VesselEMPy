#!/usr/bin/env python3
"""Annotation-free vessel morphometrics, UMAP and clustering experiment.

`fit` only reads geometric columns and graph connectivity. `evaluate` overlays
reference annotations after the embedding/cluster artifact has been frozen.
Neither mode changes production results. Optional UMAP dependencies are isolated
in .tools/analysis-highdim; existing numpy/scipy/sklearn remain in the project env.
"""
from VesselEMPy.research_paths import research_path
from VesselEMPy.morphology import standardize, internal_scores
import argparse
from collections import Counter, deque
import csv
import importlib.metadata
import json
import os
from pathlib import Path
import sys
import time

import numpy as np

from VesselEMPy.analysis_io import read_table, col, write_json
from VesselEMPy.analysis_io import table, sha

ROOT = Path(__file__).resolve().parents[1]
PAPER = research_path('paper')
RUN = research_path('shared') / 'pipeline-thinning/mouse_full_caliber'
FEATURES = ['relative_radius', 'relative_length', 'straightness', 'radius_cv',
            'end_radius_asymmetry', 'mean_opening_angle', 'min_continuation_angle',
            'max_continuation_angle', 'max_neighbor_radius_ratio',
            'min_neighbor_radius_ratio', 'hops_to_large_caliber']
LABEL_NAMES = ['capillary', 'major', 'transition_terminal']


def geometry_matrix(rows, metrics, max_spacing_um=1.28):
    """Deliberate allowlist: no annotation or global-position columns accessed."""
    from sklearn.cluster import KMeans
    from threadpoolctl import threadpool_limits
    radius = col(rows, 'radius_median_um')
    length = col(rows, 'length_um')
    with threadpool_limits(limits=2):
        km = KMeans(n_clusters=2, random_state=42, n_init=10).fit(radius[:,None])
    large = km.labels_ == np.argmax(km.cluster_centers_[:,0])
    neighbors = [set() for _ in rows]
    assert np.array_equal(col(rows, 'branch_id', int), np.arange(1,len(rows)+1))
    for a,b in metrics['connectivity_edges']:
        neighbors[a-1].add(b-1)
        neighbors[b-1].add(a-1)
    hops = np.full(len(rows), -1, int)
    hops[large] = 0
    queue = deque(np.flatnonzero(large).tolist())
    while queue:
        a = queue.popleft()
        for b in neighbors[a]:
            if hops[b] < 0:
                hops[b] = hops[a]+1
                queue.append(b)
    hops = hops.astype(float)
    hops[hops < 0] = np.nan
    x = np.column_stack([radius/np.median(radius), length/np.median(length),
                         col(rows,'straightness'), col(rows,'radius_cv'),
                         col(rows,'end_radius_asymmetry'),
                         col(rows,'opening_angle_mean_deg')/180,
                         col(rows,'continuation_angle_min_deg')/180,
                         col(rows,'continuation_angle_max_deg')/180,
                         col(rows,'neighbor_radius_ratio_max'),
                         col(rows,'neighbor_radius_ratio_min'), hops])
    quality = (length >= 6*max_spacing_um) & (col(rows,'node_count') >= 5)
    log_x = x.copy()
    for j in [0,1,8,9]:
        log_x[:,j] = np.log(x[:,j])
    for j in [3,4,10]:
        log_x[:,j] = np.log1p(x[:,j])
    return x,log_x,quality,large,sorted(km.cluster_centers_[:,0].tolist())






def fit(args):
    from sklearn.cluster import KMeans, HDBSCAN
    from sklearn.decomposition import PCA
    from sklearn.mixture import GaussianMixture
    from sklearn.metrics import adjusted_rand_score
    from sklearn.manifold import trustworthiness
    from threadpoolctl import threadpool_limits
    sys.path.insert(0,str(ROOT/'.tools/analysis-highdim'))
    os.environ.setdefault('NUMBA_NUM_THREADS','2')
    os.environ.setdefault('NUMBA_CACHE_DIR',str(ROOT/'.tools/cache/numba-highdim'))
    import umap
    start = time.perf_counter()
    args.output.mkdir(parents=True,exist_ok=True)
    if (args.output/'unsupervised.npz').exists():
        raise FileExistsError('Use a new output directory for fit')
    # Fixed before any reference labels are accessed by the evaluation stage.
    plan = dict(features=FEATURES,primary_transform='log of positive size/ratio features, log1p of variation/hops; per-volume z scores',
                primary_quality='length >= 6*max voxel spacing (7.68 um here), >=5 skeleton nodes; no annotation-based exclusion',
                primary_umap=dict(n_neighbors=15,min_dist=.1,n_components=2,random_state=13,n_epochs=300),
                sensitivity='raw z scores, seed 29, n_neighbors 50, and all branches',
                density_embedding=dict(n_neighbors=30,min_dist=0.,n_components=5,random_state=13,n_epochs=300),
                clustering='KMeans k=2..6; full-covariance GMM k=1..6 selected by BIC; HDBSCAN in original and 5D UMAP spaces',
                hdbscan='min_cluster_size=ceil(1% of eligible branches), min_samples=15, EOM',
                anatomical_labels='Not used in features, exclusion, embedding, clustering, parameter choice or cluster-to-binary mapping.',
                binary_mapping='For two-cluster methods only, greater median own radius -> noncapillary candidate. No anatomical mapping for multi-cluster methods.',
                limitations='UMAP can introduce gaps/distort density; check original-space structure, settings and resampling. No supervised fitting.')
    write_json(args.output/'analysis_plan.json',plan)
    rows = read_table(args.features)
    metrics = json.loads((args.run/'metrics.json').read_text())
    raw,logged,quality,large,centers = geometry_matrix(rows,metrics)
    use = np.flatnonzero(quality)
    x,preprocess = standardize(logged[use])
    xraw,raw_preprocess = standardize(raw[use])
    all_x,_ = standardize(logged)
    intrinsic = x[:,:8]
    ids = col(rows,'branch_id',int)
    radius = col(rows,'radius_median_um')[use]
    arrays = dict(branch_ids=ids[use],all_branch_ids=ids,quality=quality,feature_raw=raw[use],
                  feature_log=logged[use],feature_z=x,feature_raw_z=xraw,
                  original_radius_kmeans=large[use].astype(int))
    models,results,embeddings = {},{},{}
    with threadpool_limits(limits=2):
        for k in range(2,7):
            name=f'kmeans_{k}'
            model=KMeans(n_clusters=k,n_init=20,random_state=13).fit(x)
            arrays[name]=model.labels_;models[name]=model
            results[name]=internal_scores(x,model.labels_)
        for name,values in [('radius_raw_kmeans2',radius[:,None]),
                            ('radius_log_kmeans2',np.log(radius)[:,None]),
                            ('intrinsic_kmeans2',intrinsic),('raw_features_kmeans2',xraw)]:
            model=KMeans(n_clusters=2,n_init=20,random_state=13).fit(values)
            arrays[name]=model.labels_
            results[name]=internal_scores(x,model.labels_)
        all_model=KMeans(n_clusters=2,n_init=20,random_state=13).fit(all_x)
        arrays['all_rows_kmeans2']=all_model.labels_[use]
        results['all_rows_kmeans2']=internal_scores(x,arrays['all_rows_kmeans2'])
        gmm_bics={}
        for k in range(1,7):
            model=GaussianMixture(n_components=k,covariance_type='full',n_init=2,
                                  reg_covar=1e-5,max_iter=300,random_state=13).fit(x)
            name=f'gmm_{k}'
            arrays[name]=model.predict(x);models[name]=model
            results[name]=dict(**internal_scores(x,arrays[name]),bic=float(model.bic(x)),converged=bool(model.converged_))
            gmm_bics[k]=model.bic(x)
        best_k=min(gmm_bics,key=gmm_bics.get)
        arrays['gmm_bic']=arrays[f'gmm_{best_k}']
        results['gmm_bic']=dict(results[f'gmm_{best_k}'],selected_k=best_k)
        best_km=max(range(2,7),key=lambda k:results[f'kmeans_{k}']['silhouette_in_original_features'])
        arrays['kmeans_silhouette']=arrays[f'kmeans_{best_km}']
        results['kmeans_silhouette']=dict(results[f'kmeans_{best_km}'],selected_k=best_km)
        min_cluster=int(np.ceil(.01*len(x)))
        hdb=HDBSCAN(min_cluster_size=min_cluster,min_samples=15,cluster_selection_method='eom',n_jobs=2)
        arrays['hdbscan_original']=hdb.fit_predict(x)
        results['hdbscan_original']=internal_scores(x,arrays['hdbscan_original'])
        arrays['pca2']=PCA(n_components=2,random_state=13).fit_transform(x)
    print(json.dumps(dict(stage='original_feature_clustering',seconds=time.perf_counter()-start,
                          eligible=len(x),gmm_bic_k=best_k,kmeans_silhouette_k=best_km)),flush=True)
    specs=[('umap2',x,15,.1,2,13),('umap2_seed29',x,15,.1,2,29),
           ('umap2_neighbors50',x,50,.1,2,13),('umap2_raw',xraw,15,.1,2,13),
           ('umap5',x,30,0.,5,13),('umap5_seed29',x,30,0.,5,29)]
    for name,values,nn,dist,dims,seed in specs:
        clock=time.perf_counter()
        with threadpool_limits(limits=2):
            embedding=umap.UMAP(n_neighbors=nn,min_dist=dist,n_components=dims,
                                random_state=seed,n_jobs=1,n_epochs=300).fit_transform(values)
        arrays[name]=embedding
        embeddings[name]=dict(seconds=time.perf_counter()-clock,n_neighbors=nn,min_dist=dist,
                              n_components=dims,seed=seed)
        print(json.dumps(dict(stage=name,seconds=embeddings[name]['seconds'])),flush=True)
    with threadpool_limits(limits=2):
        for key in ['umap5','umap5_seed29']:
            name='hdbscan_'+key
            model=HDBSCAN(min_cluster_size=min_cluster,min_samples=15,cluster_selection_method='eom',n_jobs=2)
            arrays[name]=model.fit_predict(arrays[key])
            results[name]=internal_scores(x,arrays[name])
        # A shuffled-feature null preserves each marginal distribution but
        # destroys their joint relationships. It does not use anatomy.
        rng=np.random.default_rng(13)
        shuffled=np.column_stack([rng.permutation(x[:,j]) for j in range(x.shape[1])])
        null_model=KMeans(n_clusters=best_km,n_init=20,random_state=13).fit(shuffled)
        null=dict(kmeans_k=best_km,**internal_scores(shuffled,null_model.labels_))
        # Bootstrap the full preprocessing and fit, then compare assignments
        # on the original complete eligible set; class numbers are arbitrary.
        stability=[]
        for seed in [17,29,71]:
            train=np.random.default_rng(seed).choice(len(x),int(.8*len(x)),replace=False)
            bx,_=standardize(logged[use],train)
            for name,k,kind in [('kmeans_2',2,'kmeans'),('kmeans_silhouette',best_km,'kmeans'),('gmm_bic',best_k,'gmm')]:
                if kind=='kmeans':model=KMeans(n_clusters=k,n_init=20,random_state=13).fit(bx[train])
                else:model=GaussianMixture(n_components=k,covariance_type='full',n_init=2,reg_covar=1e-5,max_iter=300,random_state=13).fit(bx[train])
                predicted=model.predict(bx)
                stability.append(dict(method=name,seed=seed,train_fraction=.8,adjusted_rand=float(adjusted_rand_score(arrays[name],predicted))))
        shared=(arrays['hdbscan_umap5']>=0)&(arrays['hdbscan_umap5_seed29']>=0)
        density_stability=dict(shared_assigned_fraction=float(shared.mean()),
            ari_all=float(adjusted_rand_score(arrays['hdbscan_umap5'],arrays['hdbscan_umap5_seed29'])),
            ari_both_assigned=float(adjusted_rand_score(arrays['hdbscan_umap5'][shared],arrays['hdbscan_umap5_seed29'][shared])) if shared.sum()>1 else None)
        sample=np.random.default_rng(13).choice(len(x),min(1800,len(x)),replace=False)
        for name in ['pca2','umap2','umap2_seed29','umap2_neighbors50','umap2_raw']:
            embeddings.setdefault(name,{})['trustworthiness_k10_subsample']=float(trustworthiness(x[sample],arrays[name][sample],n_neighbors=10))
    np.savez_compressed(args.output/'unsupervised.npz',**arrays)
    write_json(args.output/'fit_results.json',dict(plan=plan,features=FEATURES,preprocess=preprocess,raw_preprocess=raw_preprocess,
             original_feature_clustering=results,embeddings=embeddings,bootstrap_stability=stability,
             density_seed_stability=density_stability,feature_shuffle_null=null,
             full_rows=len(rows),eligible_rows=len(x),excluded_short_or_few_nodes=len(rows)-len(x),
             radius_seed_centers_um=centers,fit_seconds=time.perf_counter()-start,
             input_sha256={str(args.features):sha(args.features),str(args.run/'metrics.json'):sha(args.run/'metrics.json')},
             frozen_unsupervised_sha256=sha(args.output/'unsupervised.npz'),script_sha256=sha(Path(__file__)),
             versions={p:importlib.metadata.version(p) for p in ['numpy','scipy','scikit-learn','umap-learn','numba','llvmlite','pynndescent']},
             paper_source='https://doi.org/10.1126/science.ads6674',
             paper_method='21 morphometric coordinates standardized by z scores; unsupervised UMAP seed13/default parameters; separate density overlays and supervised RF analyses. Our vessel features and clustering extensions differ.'))
    print(json.dumps(dict(stage='fit_complete',seconds=time.perf_counter()-start,clusters=results,
                          density_stability=density_stability)),flush=True)


def evaluate(args):
    from sklearn.metrics import adjusted_rand_score,adjusted_mutual_info_score,confusion_matrix
    start=time.perf_counter()
    fit_result=json.loads((args.output/'fit_results.json').read_text())
    frozen=sha(args.output/'unsupervised.npz')
    assert frozen==fit_result['frozen_unsupervised_sha256']
    rows=read_table(args.features)
    by_id={int(r['branch_id']):r for r in rows}
    with np.load(args.output/'unsupervised.npz') as z:arrays={k:z[k] for k in z.files}
    rows=[by_id[int(i)] for i in arrays['branch_ids']]
    # First access to anatomy in the workflow is here, after all fits and
    # hyperparameter choices have been completed and saved.
    groups=col(rows,'annotation_group',object)
    subtypes=col(rows,'annotation_type',object)
    known=np.isin(groups,LABEL_NAMES)
    gt=np.array([LABEL_NAMES.index(g) if g in LABEL_NAMES else -1 for g in groups])
    radius=col(rows,'radius_median_um')
    methods=list(fit_result['original_feature_clustering'])+['original_radius_kmeans']
    comparisons,profiles,binary,assignments=[],[],[],[]
    for name in methods:
        labels=arrays[name]
        assigned=known&(labels>=0)
        entry=dict(method=name,reference_n=int(known.sum()),reference_assigned=int(assigned.sum()),
                   assigned_fraction=float(assigned.sum()/known.sum()),
                   anatomical_3group_ami=float(adjusted_mutual_info_score(gt[assigned],labels[assigned])) if assigned.any() else None,
                   binary_ami=float(adjusted_mutual_info_score(gt[assigned]>0,labels[assigned])) if assigned.any() else None,
                   binary_ari=float(adjusted_rand_score(gt[assigned]>0,labels[assigned])) if assigned.any() else None)
        comparisons.append(entry)
        for cluster in np.unique(labels):
            at=labels==cluster
            r=dict(method=name,cluster=int(cluster),branches=int(at.sum()),median_radius_um=float(np.median(radius[at])),
                   median_length_um=float(np.median(col(rows,'length_um')[at])))
            for j,feature in enumerate(FEATURES):
                r['median_z_'+feature]=float(np.median(arrays['feature_z'][at,j]))
            for g in LABEL_NAMES+['pial_candidate','mixed_noncapillary','unknown']:
                r[g]=int(np.sum(at&(groups==g)))
            profiles.append(r)
        if len(np.unique(labels))==2 and np.all(labels>=0):
            if name=='original_radius_kmeans':pred=labels.astype(bool)
            else:
                order=sorted(np.unique(labels),key=lambda k:np.median(radius[labels==k]))
                pred=labels==order[-1]
            for task,included in [('major_vs_capillary',['capillary','major']),('all_noncap_vs_capillary',LABEL_NAMES)]:
                take=np.isin(groups,included);truth=groups[take]!='capillary'
                c=confusion_matrix(truth,pred[take],labels=[0,1])
                caprec=c[0,0]/c[0].sum();nonrec=c[1,1]/c[1].sum()
                precision=c[1,1]/c[:,1].sum() if c[:,1].sum() else 0.
                binary.append(dict(method=name,task=task,n=int(take.sum()),capillary_recall=float(caprec),
                                   noncapillary_recall=float(nonrec),noncapillary_precision=float(precision),
                                   balanced_accuracy=float((caprec+nonrec)/2),confusion_counts=c.tolist()))
    table(args.output/'cluster_annotation_agreement.csv',comparisons)
    table(args.output/'cluster_profiles.csv',profiles)
    table(args.output/'binary_comparisons.csv',[{k:v for k,v in r.items() if k!='confusion_counts'} for r in binary])
    for i,r in enumerate(rows):
        assignments.append(dict(branch_id=int(r['branch_id']),annotation_group=groups[i],annotation_type=subtypes[i],
                                umap_x=float(arrays['umap2'][i,0]),umap_y=float(arrays['umap2'][i,1]),
                                **{name:int(arrays[name][i]) for name in methods}))
    table(args.output/'branch_assignments.csv',assignments)
    make_plots(rows,arrays,fit_result,profiles,args.output)
    result=dict(groups=dict(Counter(groups)),subtypes=dict(Counter(subtypes)),
                binary_comparisons=binary,cluster_agreement=comparisons,
                frozen_unsupervised_unchanged=sha(args.output/'unsupervised.npz')==frozen,
                inputs_unchanged={p:sha(Path(p))==v for p,v in fit_result['input_sha256'].items()},
                evaluation_seconds=time.perf_counter()-start)
    assert result['frozen_unsupervised_unchanged'] and all(result['inputs_unchanged'].values())
    write_json(args.output/'summary.json',result)
    print(json.dumps(dict(stage='evaluation_complete',seconds=result['evaluation_seconds'],groups=result['groups'],
                          binary=binary)),flush=True)


def make_plots(rows,a,fit_result,profiles,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from scipy.stats import gaussian_kde
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    groups=col(rows,'annotation_group',object)
    colors={'capillary':'#3976a8','major':'#cf6139','transition_terminal':'#8160a6',
            'unknown':'#cccccc','pial_candidate':'#8c9463','mixed_noncapillary':'#999999'}
    titles={'capillary':'Capillary','major':'PA / AV / PCV','transition_terminal':'Transition / terminal'}
    rng=np.random.default_rng(13)
    order=rng.permutation(len(rows))
    def anatomical(ax,z,legend=False):
        for g in ['unknown','pial_candidate','mixed_noncapillary']+LABEL_NAMES:
            ix=order[groups[order]==g]
            ax.scatter(z[ix,0],z[ix,1],s=4,alpha=.25 if g=='capillary' else .55,
                       c=colors[g],label=f'{titles.get(g,g)} ({len(ix):,})',rasterized=True,linewidths=0)
        if legend:ax.legend(fontsize=7,markerscale=2,loc='best')
        ax.set_xticks([]);ax.set_yticks([])
    def cluster_plot(ax,z,labels):
        for k in np.unique(labels):
            ix=np.flatnonzero(labels==k)
            ax.scatter(z[ix,0],z[ix,1],s=4,alpha=.45,
                       c='#bbbbbb' if k<0 else [plt.get_cmap('tab10')(int(k)%10)],
                       label='Unassigned' if k<0 else f'Cluster {k} ({len(ix):,})',rasterized=True,linewidths=0)
        ax.legend(fontsize=7,markerscale=2,loc='best')
        ax.set_xticks([]);ax.set_yticks([])
    def save(fig,name):
        for ext in ['png','pdf']:fig.savefig(out/f'{name}.{ext}',dpi=200)
        plt.close(fig)
    fig,axes=plt.subplots(2,3,figsize=(15,9),layout='constrained')
    for ax,name,title in zip(axes[0],['kmeans_silhouette','gmm_bic','hdbscan_umap5'],
                             ['KMeans: k selected by silhouette','Gaussian mixture: best BIC within k=1–6','Density clusters in 5D UMAP']):
        cluster_plot(ax,a['umap2'],a[name]);ax.set_title(title)
    anatomical(axes[1,0],a['umap2'],True);axes[1,0].set_title('How labels overlaid after fitting')
    for ax,key,title in [(axes[1,1],'radius_median_um','Median EDT radius (µm)'),(axes[1,2],'length_um','Branch length (µm)')]:
        values=np.log10(col(rows,key))
        im=ax.scatter(a['umap2'][order,0],a['umap2'][order,1],c=values[order],s=4,linewidths=0,cmap='viridis',rasterized=True)
        ax.set_xticks([]);ax.set_yticks([]);ax.set_title(title)
        fig.colorbar(im,ax=ax,label='log10 value',shrink=.7)
    fig.suptitle(f'Unsupervised vessel morphometrics: {len(rows):,} branches, 11 dimensions\nSame 2D UMAP coordinates in every panel; no anatomical position or labels used for fitting',fontsize=15)
    save(fig,'umap_overview')

    z=a['umap2'];lo=np.min(z,axis=0);hi=np.max(z,axis=0);pad=(hi-lo)*.03;lo-=pad;hi+=pad
    gx,gy=np.meshgrid(np.linspace(lo[0],hi[0],150),np.linspace(lo[1],hi[1],150))
    grid=np.vstack([gx.ravel(),gy.ravel()])
    fig,axes=plt.subplots(1,3,figsize=(14,4.5),layout='constrained')
    for ax,g in zip(axes,LABEL_NAMES):
        points=z[groups==g]
        density=gaussian_kde(points.T)(grid).reshape(gx.shape)
        levels=np.quantile(density,[.55,.75,.87,.94,.98,.995])
        ax.scatter(z[:,0],z[:,1],s=2,c='#ddd',alpha=.35,rasterized=True,linewidths=0)
        ax.contour(gx,gy,density,levels=np.unique(levels),colors=colors[g],linewidths=1)
        ax.set_xlim(lo[0],hi[0]);ax.set_ylim(lo[1],hi[1]);ax.set_xticks([]);ax.set_yticks([])
        ax.set_title(f'{titles[g]} (n={len(points):,})')
    fig.suptitle('Anatomical density overlays on one annotation-free UMAP\nEach group has unit total density; contours describe overlap, not independently discovered clusters',fontsize=13)
    save(fig,'anatomical_density_overlays')

    fig,axes=plt.subplots(3,4,figsize=(15,10),layout='constrained')
    for j,ax in enumerate(axes.flat):
        if j>=len(FEATURES):ax.axis('off');continue
        im=ax.scatter(z[order,0],z[order,1],c=a['feature_z'][order,j],vmin=-2,vmax=2,cmap='coolwarm',s=4,linewidths=0,rasterized=True)
        ax.set_title(FEATURES[j].replace('_',' '),fontsize=10);ax.set_xticks([]);ax.set_yticks([])
    fig.colorbar(im,ax=list(axes.flat)[:-1],label='Standardized feature value',shrink=.6)
    fig.suptitle('What organizes the embedding? Geometry features only',fontsize=15)
    save(fig,'umap_feature_maps')

    fig,axes=plt.subplots(2,3,figsize=(14,9),layout='constrained')
    variants=[('pca2','Linear PCA'),('umap2','UMAP: 15 neighbors, seed 13'),
              ('umap2_seed29','UMAP: 15 neighbors, seed 29'),('umap2_neighbors50','UMAP: 50 neighbors, seed 13'),
              ('umap2_raw','UMAP: raw feature z scores'),('umap5','First two coordinates of 5D UMAP')]
    for ax,(name,title) in zip(axes.flat,variants):
        anatomical(ax,a[name]);ax.set_title(title)
    fig.suptitle('Embedding sensitivity: anatomical labels overlaid afterward\nDifferent embedding axes are not directly comparable',fontsize=14)
    save(fig,'embedding_sensitivity')

    fig,axes=plt.subplots(1,3,figsize=(14,6),layout='constrained')
    for ax,method in zip(axes,['kmeans_silhouette','gmm_bic','hdbscan_umap5']):
        rr=[r for r in profiles if r['method']==method]
        counts=np.array([[r[g] for g in LABEL_NAMES] for r in rr])
        frac=counts/np.maximum(counts.sum(1,keepdims=True),1)
        ax.imshow(frac,vmin=0,vmax=1,cmap='Blues',aspect='auto')
        for i in range(len(rr)):
            for j in range(3):ax.text(j,i,f'{counts[i,j]}\n{frac[i,j]:.0%}',ha='center',va='center',color='white' if frac[i,j]>.6 else 'black',fontsize=8)
        ax.set_yticks(range(len(rr)),['Unassigned' if r['cluster']<0 else f'C{r["cluster"]}' for r in rr])
        ax.set_xticks(range(3),['Capillary','Major','Transition /\nterminal'],rotation=30,ha='right')
        ax.set_title(method.replace('_',' '))
    fig.suptitle('Composition of discovered groups: counts and within-group percentages\nOnly confidently mapped annotations shown; large capillary prevalence affects purity',fontsize=13)
    save(fig,'cluster_annotation_composition')

    fig,ax=plt.subplots(figsize=(13,5),layout='constrained')
    rr=[r for r in profiles if r['method']=='kmeans_silhouette']
    prototypes=np.array([[r['median_z_'+f] for f in FEATURES] for r in rr])
    im=ax.imshow(prototypes,vmin=-2,vmax=2,cmap='coolwarm',aspect='auto')
    ax.set_xticks(range(len(FEATURES)),[f.replace('_',' ') for f in FEATURES],rotation=35,ha='right')
    ax.set_yticks(range(len(rr)),[f'C{r["cluster"]}: {r["branches"]:,} branches' for r in rr])
    for i in range(len(rr)):
        for j in range(len(FEATURES)):ax.text(j,i,f'{prototypes[i,j]:.1f}',ha='center',va='center',fontsize=8)
    fig.colorbar(im,ax=ax,label='Cluster median standardized feature')
    ax.set_title('Geometric descriptions of the KMeans groups\nCluster count chosen by silhouette in original feature space; no annotations used')
    save(fig,'cluster_geometry_profiles')

    subtype=col(rows,'annotation_type',object)
    fig,axes=plt.subplots(1,3,figsize=(13,4.5),layout='constrained')
    for ax,t,color in zip(axes,['PA','AV','PCV'],['#cf513b','#3979ab','#7764a1']):
        at=subtype==t
        ax.scatter(z[:,0],z[:,1],s=2,c='#ddd',alpha=.3,rasterized=True,linewidths=0)
        ax.scatter(z[at,0],z[at,1],s=8,c=color,alpha=.65,rasterized=True,linewidths=0)
        ax.set_title(f'{t}: {at.sum()} branches');ax.set_xticks([]);ax.set_yticks([])
        ax.set_xlim(lo[0],hi[0]);ax.set_ylim(lo[1],hi[1])
    fig.suptitle('Artery/vein annotations overlaid on the same all-vessel embedding\nSubtypes did not enter fitting or parameter selection',fontsize=13)
    save(fig,'artery_vein_overlay')


def self_check(args):
    from sklearn.metrics import adjusted_rand_score
    rows=read_table(args.features)
    metrics=json.loads((args.run/'metrics.json').read_text())
    raw,logged,q,large,_=geometry_matrix(rows,metrics)
    # Annotation permutation cannot change any input to embedding or clustering.
    scrambled=[dict(r) for r in rows]
    for r in scrambled:
        r['annotation_group']='permuted';r['annotation_type']='permuted'
        r['reference_binary']=-999;r['reference_capillary_id']=-999
    raw2,logged2,q2,large2,_=geometry_matrix(scrambled,metrics)
    assert np.allclose(raw,raw2,equal_nan=True) and np.array_equal(q,q2) and np.array_equal(large,large2)
    # Uniformly rescale geometry and acquisition spacing together.
    scaled=[dict(r) for r in rows]
    for r in scaled:
        r['radius_median_um']*=3.7;r['length_um']*=3.7
    raw3,log3,q3,large3,_=geometry_matrix(scaled,metrics,max_spacing_um=1.28*3.7)
    assert np.allclose(raw,raw3,equal_nan=True) and np.array_equal(q,q3) and np.array_equal(large,large3)
    # No global orientation or position fields occur in the feature allowlist.
    from analyze_morphology_by_annotation import geometric_features,quarter_vector
    p=np.array([[0.,0.,0.],[2.,1.,0.],[3.,2.,1.],[5.,3.,1.]])
    rot,_=np.linalg.qr(np.random.default_rng(13).normal(size=(3,3)))
    f=geometric_features(p,np.array([1.,1.2,1.1,1.3]))
    g=geometric_features(p@rot,np.array([1.,1.2,1.1,1.3]))
    for key in ['length_um','straightness','radius_cv','end_radius_asymmetry']:assert np.isclose(f[key],g[key])
    arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
    assert np.allclose(quarter_vector(p,arc)@rot,quarter_vector(p@rot,arc))
    result=dict(annotation_permutation_invariant=True,uniform_scale_invariant=True,
                quality_filter_scales_with_voxel_spacing=True,rotation_invariant_geometry=True,
                total_rows=len(rows),eligible=int(q.sum()),feature_count=len(FEATURES))
    args.output.mkdir(parents=True,exist_ok=True)
    write_json(args.output/'analytic_checks.json',result)
    print(json.dumps(result),flush=True)


def ablate_context(args):
    """Check whether a discrete radius-seed hop feature creates the UMAP island.

    This follow-up is motivated by inspecting the input construction and feature
    maps, not an attempt to select parameters by anatomical agreement. Preserve
    the initial frozen experiment and report both versions.
    """
    from sklearn.cluster import KMeans,HDBSCAN
    from sklearn.mixture import GaussianMixture
    from sklearn.metrics import adjusted_rand_score,confusion_matrix
    from threadpoolctl import threadpool_limits
    sys.path.insert(0,str(ROOT/'.tools/analysis-highdim'))
    os.environ.setdefault('NUMBA_NUM_THREADS','2')
    os.environ.setdefault('NUMBA_CACHE_DIR',str(ROOT/'.tools/cache/numba-highdim'))
    import umap
    start=time.perf_counter()
    with np.load(args.output/'unsupervised.npz') as z:base={k:z[k] for k in z.files}
    if (args.output/'context_ablation.npz').exists():raise FileExistsError('Ablation already exists')
    matrices={'no_seed_hops':base['feature_z'][:,:10], 'no_caliber_context':base['feature_z'][:,:8]}
    arrays={'branch_ids':base['branch_ids']}
    report={}
    write_json(args.output/'context_ablation_plan.json',dict(
        reason='A hard caliber-seed hop feature may impose a discrete boundary; test embeddings without it, then without neighboring-caliber context.',
        feature_sets={k:FEATURES[:x.shape[1]] for k,x in matrices.items()},
        frozen_initial_sha256=sha(args.output/'unsupervised.npz'),
        settings='Same z scores, quality mask and UMAP settings; KMeans k=2..6 by original-space silhouette; GMM k=2; HDBSCAN original/5D.',
        annotation_use='Only post-fit evaluation; all comparisons retained, no parameter selection by reference agreement.'))
    for name,x in matrices.items():
        clock=time.perf_counter();stats={}
        with threadpool_limits(limits=2):
            for k in range(2,7):
                model=KMeans(n_clusters=k,n_init=20,random_state=13).fit(x)
                key=f'{name}_kmeans{k}';arrays[key]=model.labels_
                stats[f'kmeans{k}']=internal_scores(x,model.labels_)
            best=max(range(2,7),key=lambda k:stats[f'kmeans{k}']['silhouette_in_original_features'])
            arrays[name+'_kmeans_best']=arrays[f'{name}_kmeans{best}']
            model=GaussianMixture(n_components=2,covariance_type='full',n_init=2,
                                  reg_covar=1e-5,max_iter=300,random_state=13).fit(x)
            arrays[name+'_gmm2']=model.predict(x)
            stats['gmm2']=internal_scores(x,arrays[name+'_gmm2'])
            arrays[name+'_hdb_original']=HDBSCAN(min_cluster_size=int(np.ceil(.01*len(x))),min_samples=15,n_jobs=2).fit_predict(x)
            stats['hdb_original']=internal_scores(x,arrays[name+'_hdb_original'])
        for dims,nn,dist in [(2,15,.1),(5,30,0.)]:
            with threadpool_limits(limits=2):
                embedding=umap.UMAP(n_neighbors=nn,min_dist=dist,n_components=dims,
                                    random_state=13,n_jobs=1,n_epochs=300).fit_transform(x)
            arrays[f'{name}_umap{dims}']=embedding
        with threadpool_limits(limits=2):
            arrays[name+'_hdb5']=HDBSCAN(min_cluster_size=int(np.ceil(.01*len(x))),min_samples=15,n_jobs=2).fit_predict(arrays[name+'_umap5'])
            stats['hdb5']=internal_scores(x,arrays[name+'_hdb5'])
            stability=[]
            for seed in [17,29,71]:
                train=np.random.default_rng(seed).choice(len(x),int(.8*len(x)),replace=False)
                bx,_=standardize(base['feature_log'][:,:x.shape[1]],train)
                model=KMeans(n_clusters=best,n_init=20,random_state=13).fit(bx[train])
                stability.append(float(adjusted_rand_score(arrays[name+'_kmeans_best'],model.predict(bx))))
        report[name]=dict(feature_count=x.shape[1],kmeans_best_k=best,metrics=stats,
                          kmeans_best_resampling_ari=stability,seconds=time.perf_counter()-clock)
        print(json.dumps(dict(stage=name,seconds=report[name]['seconds'],best_k=best)),flush=True)
    np.savez_compressed(args.output/'context_ablation.npz',**arrays)
    frozen=sha(args.output/'context_ablation.npz')
    write_json(args.output/'context_ablation_fit.json',dict(results=report,frozen_sha256=frozen,fit_seconds=time.perf_counter()-start))
    # Begin reference evaluation only after the ablated fits have been frozen.
    by_id={int(r['branch_id']):r for r in read_table(args.features)}
    rows=[by_id[int(i)] for i in arrays['branch_ids']]
    groups=col(rows,'annotation_group',object);radius=col(rows,'radius_median_um')
    records,profiles=[],[]
    for name,x in matrices.items():
        for method in ['kmeans2','kmeans_best','gmm2','hdb_original','hdb5']:
            labels=arrays[name+'_'+method]
            for c in np.unique(labels):
                at=labels==c
                row=dict(feature_set=name,method=method,cluster=int(c),n=int(at.sum()),
                         median_radius_um=float(np.median(radius[at])),median_length_um=float(np.median(col(rows,'length_um')[at])))
                row.update({g:int(np.sum(at&(groups==g))) for g in LABEL_NAMES+['pial_candidate','mixed_noncapillary','unknown']})
                profiles.append(row)
            if len(np.unique(labels))==2 and np.all(labels>=0):
                larger=max(np.unique(labels),key=lambda c:np.median(radius[labels==c]))
                pred=labels==larger
                for task,glist in [('major_vs_capillary',LABEL_NAMES[:2]),('all_noncap_vs_capillary',LABEL_NAMES)]:
                    take=np.isin(groups,glist);y=groups[take]!='capillary'
                    c=confusion_matrix(y,pred[take],labels=[0,1])
                    cap=c[0,0]/c[0].sum();noncap=c[1,1]/c[1].sum()
                    records.append(dict(feature_set=name,method=method,task=task,n=int(take.sum()),
                                        capillary_recall=float(cap),noncapillary_recall=float(noncap),
                                        balanced_accuracy=float(.5*(cap+noncap))))
    table(args.output/'context_ablation_profiles.csv',profiles)
    table(args.output/'context_ablation_binary.csv',records)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,3,figsize=(14,9),layout='constrained')
    variants=[('Initial 11 features',base['umap2'],base['kmeans_silhouette']),
              ('10 features: remove seed-derived hops',arrays['no_seed_hops_umap2'],arrays['no_seed_hops_kmeans_best']),
              ('8 features: also remove caliber neighbors',arrays['no_caliber_context_umap2'],arrays['no_caliber_context_kmeans_best'])]
    colors={'capillary':'#3976a8','major':'#cf6139','transition_terminal':'#8160a6',
            'unknown':'#ccc','pial_candidate':'#8c9463','mixed_noncapillary':'#999'}
    for j,(title,z,labels) in enumerate(variants):
        for c in np.unique(labels):
            at=labels==c;axes[0,j].scatter(z[at,0],z[at,1],s=3,alpha=.4,
                         color=plt.get_cmap('tab10')(int(c)%10),linewidths=0,rasterized=True)
        for g in ['unknown','pial_candidate','mixed_noncapillary']+LABEL_NAMES:
            at=groups==g;axes[1,j].scatter(z[at,0],z[at,1],s=3,alpha=.3 if g=='capillary' else .6,
                                        color=colors[g],linewidths=0,rasterized=True,label=g)
        axes[0,j].set_title(title)
        for ax in axes[:,j]:ax.set_xticks([]);ax.set_yticks([])
    axes[1,0].legend(fontsize=7,markerscale=2,loc='best')
    axes[0,0].set_ylabel('Unsupervised KMeans groups')
    axes[1,0].set_ylabel('Reference anatomy overlaid')
    fig.suptitle('Does the structure survive removing derived caliber context?\nEvery embedding and cluster fit is independent of anatomical labels',fontsize=14)
    for ext in ['png','pdf']:fig.savefig(args.output/f'context_ablation.{ext}',dpi=200)
    plt.close(fig)
    assert sha(args.output/'context_ablation.npz')==frozen
    write_json(args.output/'context_ablation_summary.json',dict(results=report,binary_comparisons=records,
               frozen_fit_unchanged=True,total_seconds=time.perf_counter()-start))
    print(json.dumps(dict(stage='context_ablation_complete',seconds=time.perf_counter()-start,binary=records)),flush=True)


def rank_diagnostic(args):
    """Compare separation at matched operating points, not just default cutoffs."""
    from sklearn.mixture import GaussianMixture
    from sklearn.metrics import roc_auc_score,average_precision_score,roc_curve
    from threadpoolctl import threadpool_limits
    with np.load(args.output/'unsupervised.npz') as z:base={k:z[k] for k in z.files}
    with np.load(args.output/'context_ablation.npz') as z:abl={k:z[k] for k in z.files}
    byid={int(r['branch_id']):r for r in read_table(args.features)}
    rows=[byid[int(i)] for i in base['branch_ids']]
    radius=col(rows,'radius_median_um');group=col(rows,'annotation_group',object)
    scores={'radius_only':radius};verified={}
    for name,x,expected in [('gmm11',base['feature_z'],base['gmm_2']),
                           ('gmm10_no_seed_hops',base['feature_z'][:,:10],abl['no_seed_hops_gmm2']),
                           ('gmm8_no_caliber_context',base['feature_z'][:,:8],abl['no_caliber_context_gmm2'])]:
        with threadpool_limits(limits=2):
            model=GaussianMixture(n_components=2,covariance_type='full',n_init=2,
                                  reg_covar=1e-5,max_iter=300,random_state=13).fit(x)
            labels=model.predict(x);posterior=model.predict_proba(x)
        assert np.array_equal(labels,expected),name
        verified[name]=True
        larger=max([0,1],key=lambda k:np.median(radius[labels==k]))
        scores[name]=posterior[:,larger]
    records=[]
    for task,names in [('major_vs_capillary',LABEL_NAMES[:2]),('all_noncap_vs_capillary',LABEL_NAMES)]:
        use=np.isin(group,names);y=group[use]!='capillary'
        for name,values in scores.items():
            fpr,tpr,_=roc_curve(y,values[use]);allowed=fpr<=.02+1e-12
            records.append(dict(task=task,method=name,roc_auc=float(roc_auc_score(y,values[use])),
                                average_precision=float(average_precision_score(y,values[use])),
                                noncap_recall_at_cap_recall_ge_98=float(tpr[allowed].max())))
    write_json(args.output/'ranking_diagnostic.json',dict(scores=records,refits_reproduce_frozen_labels=verified,
               interpretation='Unsupervised GMM component selected by median own radius, not by anatomy. ROC operating points are descriptive evaluations, not selected deployment thresholds.',
               frozen_unsupervised_sha256=sha(args.output/'unsupervised.npz')))
    print(json.dumps(records),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['fit','evaluate','self-check','ablate-context','rank-diagnostic'])
    p.add_argument('--features',type=Path,default=PAPER/'analysis/morphology_annotation_2026-11-07/branch_features.csv')
    p.add_argument('--run',type=Path,default=RUN)
    p.add_argument('--output',type=Path,default=PAPER/'analysis/unsupervised_morphology_2026-11-07')
    args=p.parse_args()
    {'fit':fit,'evaluate':evaluate,'self-check':self_check,'ablate-context':ablate_context,
     'rank-diagnostic':rank_diagnostic}[args.mode](args)


if __name__=='__main__':main()
