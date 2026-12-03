#!/usr/bin/env python3
"""Compare k=2/3 initial geometry clusters on the accepted cleaned mouse graph.

No dense segmentation is computed. Fits are frozen before annotation evaluation.
"""
from VesselEMPy.research_paths import research_path
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
from threadpoolctl import threadpool_limits

from VesselEMPy.graph import build_graph
from VesselEMPy.io import load_arrays, save_arrays
from VesselEMPy.analysis_io import read_table, col, write_json
from VesselEMPy.analysis_io import sha, table
from VesselEMPy.morphology import branch_axes, orientation_block
from VesselEMPy.morphology import standardize
from classify_spatial_vessels import matrix, hierarchy, FEATURES

REPO=Path(__file__).resolve().parents[1]
PAPER=research_path('paper')
CLEANUP=PAPER/'analysis/stud_cleanup_direct_2026-11-07'
OLD_RUN=research_path('shared') / 'pipeline-thinning/mouse_full_branch'
OLD_FEATURES=PAPER/'analysis/morphology_annotation_2026-11-07/branch_features.csv'
OLD_FIT=PAPER/'analysis/spatial_classification_2026-11-07/geometry_rules_trunks'
OUTPUT=PAPER/'analysis/cleaned_classification_k2_k3_2026-11-07'
COLORS={1:'#9ba9ae',2:'#e29b36',3:'#9d68bc',4:'#35a78d',5:'#577dbe'}
INITIAL_COLORS={2:{1:'#9ba9ae',2:'#35a78d'},3:{1:'#9ba9ae',2:'#35a78d',3:'#e29b36'}}
NAMES={1:'Capillary-like',2:'Upper thick transverse',3:'Lower thick transverse',
       4:'Penetrating candidate',5:'Other noncapillary candidate'}


def prepare(args):
    start=time.perf_counter();root=args.output
    if root.exists():raise FileExistsError('Use a fresh comparison directory')
    root.mkdir(parents=True);run=root/'graph';run.mkdir()
    plan=dict(skeleton=str(CLEANUP/'skeleton.npz'),scope='Graph, branch measurements, classification and skeleton display only; no dense segmentation.',
        initial_k=[2,3],primary_features=FEATURES,
        feature_blocks='Identical to previous final fit: log-radius variance 4; other 13 morphology descriptors total variance 1; undirected orientation tensor total variance 1; XYZ total variance 1.',
        normalization='Per-volume imputation and standardization using length>=7.68 um, >=5-node branches; predict all branches.',
        initial_fit='KMeans initialized from k-class per-volume log-radius KMeans, then fit in the same combined feature space. No annotation columns used.',
        mapping='Initial classes ordered by measured median radius. k=3 remains small/intermediate/large geometric groups, not anatomical identities.',
        binary_diagnostics=['k2: larger class is noncapillary candidate','k3 primary: intermediate+large are noncapillary candidates','k3 alternative: large only is noncapillary candidate'],
        secondary_hierarchy='Repeat the previous orientation/thickness/upper-lower subdivision within the selected noncapillary group. For k3 primary this pools intermediate+large; raw k3 labels remain separately available.',
        annotation_use='Evaluate frozen fits only. Report both k3 binary cuts; do not choose a cluster mapping or parameters using reference agreement.',
        before_after='Evaluate old frozen k2 and new predictions on retained original annotated branches via exact original-node lineage; report new-branch cohort separately.',
        robustness='Three 80% resamples with refitted preprocessing; silhouette on one fixed eligible sample of up to 4096 branches.',
        limitations='Single volume, correlated branches, imperfect annotation correspondence. Position is crop-specific; stability and silhouette do not establish anatomical validity.')
    write_json(root/'analysis_plan.json',plan)
    source_report=json.loads((CLEANUP/'report.json').read_text())
    assert sha(CLEANUP/'skeleton.npz')==source_report['output_sha256']
    skeleton=load_arrays(CLEANUP/'skeleton.npz')
    with threadpool_limits(limits=2):
        graph,branches,metrics=build_graph(skeleton,dict(radius_clusters=2,random_seed=42,correct_branch_ends=True))
    assert len(branches)==source_report['cleanup']['final_branches']==13037
    assert np.array_equal(graph['vertices'],skeleton['vertices'])
    assert np.array_equal(graph['radius'],skeleton['radius'])
    save_arrays(run/'graph.npz',**graph)
    write_json(run/'branches.json',branches);write_json(run/'metrics.json',metrics)
    write_json(run/'provenance.json',dict(source_skeleton=str(CLEANUP/'skeleton.npz'),source_sha256=sha(CLEANUP/'skeleton.npz'),
        graph_sha256=sha(run/'graph.npz'),branches_sha256=sha(run/'branches.json'),
        graph_settings=dict(radius_clusters=2,random_seed=42,correct_branch_ends=True),
        legacy_caliber_attributes='Saved by the standard graph builder; excluded from the experimental feature matrix.',seconds=time.perf_counter()-start))
    with np.load(CLEANUP/'node_mapping.npz') as f:original_ids=f['original_node_ids']
    with np.load(OLD_RUN/'graph.npz') as f:old_owner=f['branch'][original_ids];old_counts=np.bincount(f['branch'])
    pairs=np.c_[old_owner,graph['branch']];pairs=pairs[(pairs>0).all(1)]
    values,counts=np.unique(pairs,axis=0,return_counts=True)
    targets=Counter(map(int,values[:,0]))
    assert max(targets.values())==1,'A retained original branch unexpectedly split into multiple new branches'
    lineage=[dict(old_branch_id=int(a),new_branch_id=int(b),retained_owned_nodes=int(n),original_owned_nodes=int(old_counts[a]),
                  fraction_retained=float(n/old_counts[a])) for (a,b),n in zip(values,counts)]
    table(root/'branch_lineage.csv',lineage)
    write_json(root/'lineage_summary.json',dict(mapped_original_branches=len(lineage),new_branches=len(branches),
        new_branches_merging_multiple_original_branches=sum(n>1 for n in Counter(int(x['new_branch_id']) for x in lineage).values()),
        minimum_retained_fraction=min(x['fraction_retained'] for x in lineage)))
    del graph,skeleton,branches,metrics,pairs,values,counts,old_owner,original_ids
    print(json.dumps(dict(stage='graph_rebuilt',branches=13037,seconds=time.perf_counter()-start)),flush=True)
    subprocess.run([sys.executable,str(REPO/'scripts/analyze_morphology_by_annotation.py'),'measure',
        '--run',str(run),'--output',str(root/'measurements')],check=True)
    print(json.dumps(dict(stage='prepare_complete',seconds=time.perf_counter()-start)),flush=True)


def feature_space(raw,axes,xyz,indices):
    z,prep=standardize(raw,indices)
    ob,oprep=orientation_block(axes,indices)
    pos,pprep=standardize(xyz,indices)
    x=np.c_[2*z[:,0],z[:,1:]/np.sqrt(len(FEATURES)-1),ob,pos/np.sqrt(3)]
    assert np.isfinite(x).all()
    return x,dict(morphology=prep,orientation=oprep,position=pprep)


def initial_cluster(x,eligible,radius,k,seed=13):
    from sklearn.cluster import KMeans
    seed_labels=KMeans(n_clusters=k,n_init=30,random_state=13).fit_predict(np.log(radius[eligible,None]))
    centers=np.array([x[eligible][seed_labels==c].mean(0) for c in range(k)])
    model=KMeans(n_clusters=k,init=centers,n_init=1,max_iter=500,tol=1e-5,random_state=seed).fit(x[eligible])
    component=model.predict(x)
    med=np.array([np.median(radius[eligible&(component==c)]) for c in range(k)])
    order=np.argsort(med);rank=np.empty(k,np.uint32);rank[order]=np.arange(1,k+1)
    labels=rank[component]
    distance=model.transform(x)[:,order]
    distances=np.sort(distance,axis=1)
    margin=(distances[:,1]-distances[:,0])/(distances[:,1]+distances[:,0]+1e-12)
    details=dict(centers=model.cluster_centers_[order],radius_medians_um=med[order],
        inertia=float(model.inertia_),iterations=int(model.n_iter_),converged=bool(model.n_iter_<500),
        all_counts=Counter(map(int,labels)),eligible_counts=Counter(map(int,labels[eligible])))
    return labels,margin,details


def subdivide(noncap,eligible,radius,alignment,depth,seed=13):
    """The existing geometric secondary hierarchy, independent of initial k."""
    from sklearn.cluster import KMeans
    use=eligible&noncap
    z,prep=standardize(alignment[:,None],np.flatnonzero(use))
    orient=KMeans(n_clusters=2,n_init=30,random_state=seed).fit(z[use])
    oc=orient.predict(z)
    axial=int(np.argmax([alignment[use&(oc==c)].mean() for c in range(2)]))
    sizes=KMeans(n_clusters=2,n_init=30,random_state=seed).fit(np.log(radius[use,None]))
    large=sizes.predict(np.log(radius[:,None]))==int(np.argmax(sizes.cluster_centers_[:,0]))
    transverse=noncap&(oc!=axial)&large
    if (eligible&transverse).sum()<2:raise ValueError('Too few thick transverse candidates')
    dm=KMeans(n_clusters=2,n_init=30,random_state=seed).fit(depth[eligible&transverse,None])
    lower_y=int(np.argmin(dm.cluster_centers_[:,0]));dc=dm.predict(depth[:,None])
    labels=np.ones(len(radius),np.uint32)
    labels[transverse&(dc==lower_y)]=2;labels[transverse&(dc!=lower_y)]=3
    labels[noncap&(oc==axial)]=4;labels[noncap&(oc!=axial)&~large]=5
    return labels,dict(direction_alignment_threshold=float(prep['mean'][0]+prep['std'][0]*orient.cluster_centers_[:,0].mean()),
        transverse_size_threshold_um=float(np.exp(sizes.cluster_centers_[:,0].mean())),
        transverse_depth_centers_um=np.sort(dm.cluster_centers_[:,0]),all_counts=Counter(map(int,labels)))


def fit(args):
    from sklearn.metrics import adjusted_rand_score,silhouette_score
    from sklearn.decomposition import PCA
    start=time.perf_counter();root=args.output
    if (root/'classification_fit.npz').exists():raise FileExistsError('Preserve the frozen fit')
    rows=read_table(root/'measurements/branch_features.csv')
    ids=col(rows,'branch_id',int);assert np.array_equal(ids,np.arange(1,len(ids)+1))
    raw=matrix(rows);radius=col(rows,'radius_median_um')
    good=(col(rows,'length_um')>=7.68)&(col(rows,'node_count')>=5)
    xyz=np.c_[col(rows,'local_z_um'),col(rows,'local_y_um'),col(rows,'local_x_um')]
    axes=branch_axes(ids,root/'graph');align=np.abs(axes['chord_axis'][:,1])
    indices=np.flatnonzero(good);x,prep=feature_space(raw,axes['chord_axis'],xyz,indices)
    shuffled=[dict(r,annotation_group='unused',annotation_type='unused',reference_binary=-999) for r in rows]
    assert np.array_equal(matrix(shuffled),raw,equal_nan=True),'Annotation leakage into features'
    arrays=dict(branch_ids=ids,quality=good,morphology_raw=raw,weighted_features=x,position_zyx_um=xyz,
        chord_axis=axes['chord_axis'],y_alignment=align,radius_median_um=radius)
    results={};resamples=[]
    sample=np.random.default_rng(13).choice(indices,min(4096,len(indices)),replace=False)
    arrays['silhouette_sample_indices']=sample
    with threadpool_limits(limits=2):
        pca=PCA(n_components=2).fit(x[good]);arrays['pca2']=pca.transform(x)
        for k in [2,3]:
            labels,margin,details=initial_cluster(x,good,radius,k)
            final,secondary=subdivide(labels>1,good,radius,align,xyz[:,1])
            arrays[f'initial_k{k}']=labels;arrays[f'initial_k{k}_margin']=margin
            arrays[f'hierarchy_k{k}']=final
            if k==2:
                control,_,_,_=hierarchy(x,good,radius,align,xyz[:,1],mixture='weighted_kmeans',separate_trunks=True)
                assert np.array_equal(final,control),'k2 differs from the prior algorithm'
            details.update(secondary=secondary,silhouette=float(silhouette_score(x[sample],labels[sample])),
                median_distance_margin=float(np.median(margin[good])),
                fraction_margin_below_0p1=float(np.mean(margin[good]<.1)))
            results[str(k)]=details
        for seed in [17,29,71]:
            rng=np.random.default_rng(seed);sub=rng.choice(indices,int(.8*len(indices)),replace=False)
            eligible=np.zeros(len(ids),bool);eligible[sub]=True
            sx,_=feature_space(raw,axes['chord_axis'],xyz,sub)
            for k in [2,3]:
                labels,_,_=initial_cluster(sx,eligible,radius,k,seed)
                final,_=subdivide(labels>1,eligible,radius,align,xyz[:,1],seed)
                arrays[f'initial_k{k}_resample_{seed}']=labels
                arrays[f'hierarchy_k{k}_resample_{seed}']=final
                resamples.append(dict(k=k,seed=seed,
                    initial_ari=float(adjusted_rand_score(arrays[f'initial_k{k}'][good],labels[good])),
                    initial_exact=float(np.mean(arrays[f'initial_k{k}'][good]==labels[good])),
                    hierarchy_ari=float(adjusted_rand_score(arrays[f'hierarchy_k{k}'][good],final[good])),
                    hierarchy_exact=float(np.mean(arrays[f'hierarchy_k{k}'][good]==final[good]))))
    np.savez_compressed(root/'classification_fit.npz',**arrays)
    result=dict(frozen_sha256=sha(root/'classification_fit.npz'),eligible=int(good.sum()),branches=len(ids),
        input_sha256={str(root/p):sha(root/p) for p in ['analysis_plan.json','measurements/branch_features.csv','graph/graph.npz','graph/branches.json']},
        preprocess=prep,pca_explained_variance=pca.explained_variance_ratio_,variants=results,resampling=resamples,
        checks=dict(no_annotation_in_matrix=True,k2_exactly_matches_previous_algorithm=True),
        axes_fallback_ids=axes['zero_chord_pca_fallback_ids'],seconds=time.perf_counter()-start)
    write_json(root/'fit_results.json',result)
    print(json.dumps(dict(stage='fits_frozen',eligible=int(good.sum()),variants={k:dict(radius_medians=v['radius_medians_um'].tolist(),
        silhouette=v['silhouette'],counts=v['all_counts']) for k,v in results.items()},seconds=result['seconds'])),flush=True)


def binary_score(pred,groups,use,variant,cohort,weights=None):
    weights=np.ones(len(pred)) if weights is None else weights
    cap=use&(groups=='capillary');nc=use&np.isin(groups,['major','transition_terminal'])
    def rate(mask):return float(np.average(pred[mask],weights=weights[mask])) if mask.any() else None
    tn=float(weights[cap&~pred].sum());fp=float(weights[cap&pred].sum())
    fn=float(weights[nc&~pred].sum());tp=float(weights[nc&pred].sum())
    return dict(cohort=cohort,variant=variant,n=int(use.sum()),capillary=int(cap.sum()),noncapillary=int(nc.sum()),
        capillary_recall=tn/(tn+fp),noncapillary_recall=tp/(tp+fn),
        balanced_accuracy=(tn/(tn+fp)+tp/(tp+fn))/2,noncapillary_precision=tp/(tp+fp),
        overall_accuracy=(tn+tp)/(tn+fp+fn+tp),major_recall=rate(use&(groups=='major')),
        transition_recall=rate(use&(groups=='transition_terminal')),tn=tn,fp=fp,fn=fn,tp=tp)


def frozen(root):
    result=json.loads((root/'fit_results.json').read_text())
    assert sha(root/'classification_fit.npz')==result['frozen_sha256']
    for path,digest in result['input_sha256'].items():assert sha(Path(path))==digest
    return result,np.load(root/'classification_fit.npz')


def evaluate(args):
    from sklearn.metrics import adjusted_mutual_info_score,adjusted_rand_score
    root=args.output;result,a=frozen(root)
    rows=read_table(root/'measurements/branch_features.csv');good=a['quality']
    groups=col(rows,'annotation_group',object);types=col(rows,'annotation_type',object)
    known=good&np.isin(groups,['capillary','major','transition_terminal'])
    predictions={'cleaned_k2':a['initial_k2']>1,'cleaned_k3_middle_plus_large':a['initial_k3']>1,
                 'cleaned_k3_large_only':a['initial_k3']==3}
    scores=[binary_score(pred,groups,known,name,'cleaned_branches') for name,pred in predictions.items()]
    profiles=[];subtypes=[];cluster_agreement=[]
    for name in ['initial_k2','initial_k3','hierarchy_k2','hierarchy_k3']:
        labels=a[name]
        cluster_agreement.append(dict(variant=name,
            anatomical_3group_ami=float(adjusted_mutual_info_score(groups[known],labels[known])),
            anatomical_3group_ari=float(adjusted_rand_score(groups[known],labels[known]))))
        for c in np.unique(labels):
            m=labels==c;fit=m&good;ref=m&known;r=a['radius_median_um'][fit]
            profiles.append(dict(variant=name,class_id=int(c),branches=int(m.sum()),eligible=int(fit.sum()),
                radius_median_um=float(np.median(r)),radius_p10_um=float(np.percentile(r,10)),radius_p90_um=float(np.percentile(r,90)),
                length_median_um=float(np.median(col(rows,'length_um')[fit])),
                y_alignment_median=float(np.median(a['y_alignment'][fit])),
                y_position_median_um=float(np.median(a['position_zyx_um'][fit,1])),
                capillary=int((ref&(groups=='capillary')).sum()),major=int((ref&(groups=='major')).sum()),
                transition=int((ref&(groups=='transition_terminal')).sum()),
                capillary_fraction_of_annotated=float(np.mean(groups[ref]=='capillary')) if ref.any() else None))
            for t in sorted(set(types)):
                use=good&(types==t)
                subtypes.append(dict(variant=name,class_id=int(c),subtype=t,count=int((m&use).sum()),
                    fraction_of_subtype=float(m[use].mean()) if use.any() else None))
    oldrows=read_table(OLD_FEATURES);oldfit=np.load(OLD_FIT/'classification_fit.npz')
    oldresult=json.loads((OLD_FIT/'fit_results.json').read_text())
    assert sha(OLD_FIT/'classification_fit.npz')==oldresult['frozen_sha256']
    assert np.array_equal(oldfit['branch_ids'],col(oldrows,'branch_id',int))
    lineage=read_table(root/'branch_lineage.csv');oi=col(lineage,'old_branch_id',int)-1;ni=col(lineage,'new_branch_id',int)-1
    oldgroups=col(oldrows,'annotation_group',object)[oi]
    paired=oldfit['quality'][oi]&np.isin(oldgroups,['capillary','major','transition_terminal'])
    oldlabels=oldfit['all_morphology_orientation_xyz_class'][oi]
    preds={'old_k2':oldlabels>1,**{name:pred[ni] for name,pred in predictions.items()}}
    for name,pred in preds.items():
        scores.append(binary_score(pred,oldgroups,paired,name,'retained_original_branches'))
        scores.append(binary_score(pred,oldgroups,paired,name,'retained_original_length_weighted',col(oldrows,'length_um')[oi]))
    paired_change=dict(retained_original_annotated_eligible=int(paired.sum()),
        distinct_cleaned_branches_in_paired_cohort=int(len(np.unique(ni[paired]))),
        initial_changed=int(np.sum(paired&((a['initial_k2'][ni]>1)!=(oldlabels>1)))),
        hierarchy_changed=int(np.sum(paired&(a['hierarchy_k2'][ni]!=oldlabels))),
        all_retained_hierarchy_changed=int(np.sum(a['hierarchy_k2'][ni]!=oldlabels)),
        note='The same retained original branches, original annotation assignments and original eligibility in both fits. Merged new branches can correspond to several correlated original fragments; also report original-length weighting.')
    lineage_by_id={int(r['old_branch_id']):int(r['new_branch_id']) for r in lineage}
    landmarks=[]
    for oldid in [4611,4612,4678,4679,13065,13098,13099,11440,11441,11573,3992]:
        newid=lineage_by_id.get(oldid);i=newid-1 if newid else None
        landmarks.append(dict(old_branch_id=oldid,new_branch_id=newid,
            old_class=int(oldfit['all_morphology_orientation_xyz_class'][oldid-1]),
            cleaned_k2_initial=int(a['initial_k2'][i]) if newid else None,
            cleaned_k3_initial=int(a['initial_k3'][i]) if newid else None,
            cleaned_k2_hierarchy=int(a['hierarchy_k2'][i]) if newid else None,
            cleaned_k3_hierarchy=int(a['hierarchy_k3'][i]) if newid else None,
            old_length_um=float(oldrows[oldid-1]['length_um']),new_length_um=float(rows[i]['length_um']) if newid else None,
            old_radius_um=float(oldrows[oldid-1]['radius_median_um']),new_radius_um=float(rows[i]['radius_median_um']) if newid else None,
            old_y_alignment=float(oldfit['y_alignment'][oldid-1]),new_y_alignment=float(a['y_alignment'][i]) if newid else None))
    table(root/'binary_comparison.csv',scores);table(root/'class_profiles.csv',profiles)
    table(root/'subtype_composition.csv',subtypes);table(root/'landmark_classes.csv',landmarks)
    branchrows=[dict(branch_id=int(b),eligible=bool(good[i]),initial_k2=int(a['initial_k2'][i]),initial_k3=int(a['initial_k3'][i]),
        hierarchy_k2=int(a['hierarchy_k2'][i]),hierarchy_k3=int(a['hierarchy_k3'][i]),annotation_group=groups[i],annotation_type=types[i]) for i,b in enumerate(a['branch_ids'])]
    table(root/'branch_classes.csv',branchrows)
    write_json(root/'evaluation.json',dict(frozen_sha256=result['frozen_sha256'],binary=scores,profiles=profiles,
        cluster_agreement=cluster_agreement,paired_change=paired_change,landmarks=landmarks,
        cohort=dict(all_branches=len(rows),eligible=int(good.sum()),annotated_primary=int(known.sum()),
            group_counts=Counter(groups[known])),annotation_use='Evaluation only; initial cluster rank and both binary cuts fixed before evaluation.'))
    print(json.dumps(dict(stage='evaluation_complete',binary=scores,paired_change=paired_change,
        initial_profiles=[p for p in profiles if p['variant'].startswith('initial')])),flush=True)


def artifacts(args):
    """Review plots and classified skeletons only; no voxel projection."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    from VesselEMPy.attributes import attach_attribute,export_skeletons
    from cloudvolume import Skeleton
    root=args.output;result,a=frozen(root)
    evaluation=json.loads((root/'evaluation.json').read_text())
    rows=read_table(root/'measurements/branch_features.csv')
    graph=load_arrays(root/'graph/graph.npz');branches=json.loads((root/'graph/branches.json').read_text())
    vertices=graph['vertices']/1000.;polys=[vertices[np.asarray(b['nodes'])[::3]] for b in branches]
    # Keep each branch endpoint when simplifying the display only.
    polys=[np.vstack([p,vertices[b['nodes'][-1]]]) if (len(b['nodes'])-1)%3 else p for b,p in zip(branches,polys)]
    groups=col(rows,'annotation_group',object);good=a['quality']
    known=good&np.isin(groups,['capillary','major','transition_terminal'])
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    def save(fig,name):
        for extension in ['png','pdf']:fig.savefig(root/f'{name}.{extension}',dpi=170,bbox_inches='tight')
        plt.close(fig)
    def physical(ax,labels,colors):
        for c in sorted(set(labels)):
            take=np.flatnonzero(labels==c)
            ax.add_collection(LineCollection([polys[i][:,[2,1]] for i in take],colors=colors[int(c)],
                linewidths=.25 if c==1 else .65,alpha=.25 if c==1 else .85,rasterized=True))
        ax.set(xlim=(0,vertices[:,2].max()),ylim=(vertices[:,1].max(),0),xlabel='Local X (um)',ylabel='Local Y (um)')
        ax.set_aspect('equal')
    fig,axs=plt.subplots(2,4,figsize=(20,10))
    order=np.random.default_rng(13).permutation(np.flatnonzero(good))
    for j,k in enumerate([2,3]):
        labels=a[f'initial_k{k}'];colors=INITIAL_COLORS[k]
        names={1:'Small',2:'Larger'} if k==2 else {1:'Small',2:'Intermediate',3:'Large'}
        physical(axs[j,0],labels,colors);axs[j,0].set_title(f'{k} initial groups: skeleton projection')
        for c in range(1,k+1):
            ids=order[labels[order]==c]
            axs[j,1].scatter(a['pca2'][ids,0],a['pca2'][ids,1],s=3,alpha=.25,color=colors[c],rasterized=True)
            axs[j,2].scatter(a['y_alignment'][ids],a['radius_median_um'][ids],s=3,alpha=.25,color=colors[c],rasterized=True)
        axs[j,1].set(xlabel='PC1 (same weighted feature space)',ylabel='PC2',
            title=f'Silhouette in full space = {result["variants"][str(k)]["silhouette"]:.3f}')
        axs[j,2].set(xlabel='Absolute Y alignment',ylabel='Branch median radius (um)',yscale='log',title='Orientation and radius')
        bottom=np.zeros(k)
        for group,color,label in [('capillary','#9ba9ae','How capillary'),('transition_terminal','#e9a23b','How transition/terminal'),('major','#735b9d','How major')]:
            values=np.array([np.mean(groups[known&(labels==c)]==group) for c in range(1,k+1)])
            axs[j,3].bar(np.arange(k),100*values,bottom=bottom,color=color,label=label)
            bottom+=100*values
        axs[j,3].set(xticks=np.arange(k),xticklabels=list(names.values()),ylim=(0,100),ylabel='% of annotated eligible branches',title='Annotation overlay after fitting')
        axs[j,3].legend(loc='upper center',bbox_to_anchor=(.5,-.1),fontsize=8)
        axs[j,0].legend(handles=[Line2D([0],[0],color=colors[c],lw=3,label=names[c]) for c in names],loc='upper right',fontsize=8)
    fig.suptitle('Cleaned skeleton: same morphology + orientation + XYZ, changing only initial cluster count\nCluster ranks describe relative geometry; annotations are evaluation only')
    fig.tight_layout(rect=[0,0,1,.94]);save(fig,'initial_comparison')
    fig,axs=plt.subplots(1,2,figsize=(15,6))
    for ax,k in zip(axs,[2,3]):
        physical(ax,a[f'hierarchy_k{k}'],COLORS);ax.set_title(f'Initial k={k}, then same geometric subdivisions')
    fig.legend(handles=[Line2D([0],[0],color=COLORS[c],lw=3,label=NAMES[c]) for c in NAMES],loc='lower center',ncol=3)
    fig.suptitle('Final candidate classes on the cleaned graph\nk=3 pools intermediate + large for the secondary hierarchy')
    fig.tight_layout(rect=[0,.12,1,.9]);save(fig,'hierarchy_comparison')
    oldgraph=load_arrays(OLD_RUN/'graph.npz');oldvertices=oldgraph['vertices']/1000.
    oldbranches=json.loads((OLD_RUN/'branches.json').read_text());oldfit=np.load(OLD_FIT/'classification_fit.npz')
    oldlabels=oldfit['all_morphology_orientation_xyz_class']
    points=[[447142,383448,553300],[835163,434722,1011780],[1079226,308887,922904]]
    offset=np.array([282112.,245760.,316160.]);fig,axs=plt.subplots(3,3,figsize=(14,13))
    def local(ax,vv,bb,ll,point):
        center=((np.array(point)-offset)/1000)[::-1];radius=45.
        for c in range(1,6):
            pieces=[]
            for b in bb:
                if ll[b['id']-1]!=c:continue
                pts=vv[b['nodes']]
                if np.any(pts.max(0)<center-radius) or np.any(pts.min(0)>center+radius):continue
                seg=np.stack([pts[:-1],pts[1:]],axis=1);mid=seg.mean(1)
                take=(np.abs(mid-center)<=radius).all(1)
                if take.any():pieces.extend(seg[take][:,:,[2,1]])
            if pieces:ax.add_collection(LineCollection(pieces,colors=COLORS[c],linewidths=1.2 if c==1 else 2.0,alpha=.75))
        ax.plot(center[2],center[1],'+',color='black',ms=10)
        ax.set(xlim=(center[2]-radius,center[2]+radius),ylim=(center[1]+radius,center[1]-radius),xlabel='Local X (um)',ylabel='Local Y (um)')
        ax.set_aspect('equal')
    for i,point in enumerate(points):
        for j,(vv,bb,ll,title) in enumerate([(oldvertices,oldbranches,oldlabels,'Before cleanup'),
            (vertices,branches,a['hierarchy_k2'],'Cleaned, initial k=2'),(vertices,branches,a['hierarchy_k3'],'Cleaned, initial k=3')]):
            local(axs[i,j],vv,bb,ll,point);axs[i,j].set_title(f'Example {i+1}: {title}')
    fig.legend(handles=[Line2D([0],[0],color=COLORS[c],lw=3,label=NAMES[c]) for c in NAMES],loc='lower center',ncol=3)
    fig.suptitle('User landmarks: local skeleton projections (90 um cube)\nBlack + marks the supplied location; identical class colors in every panel')
    fig.tight_layout(rect=[0,.07,1,.94]);save(fig,'landmark_comparison')
    del oldgraph,oldvertices,oldbranches
    export_result={};attributed=graph
    for name in ['initial_k2','initial_k3','hierarchy_k2','hierarchy_k3']:
        destination=root/name;destination.mkdir()
        labels=a[name];lut=np.zeros(len(branches)+1,np.uint32);lut[a['branch_ids']]=labels
        attributed=attach_attribute(attributed,lut,name)
        colors=INITIAL_COLORS[int(name[-1])] if name.startswith('initial') else COLORS
        names=({1:'Small',2:'Larger'} if name=='initial_k2' else {1:'Small',2:'Intermediate',3:'Large'}) if name.startswith('initial') else NAMES
        table(destination/'branch_classes.csv',[dict(branch_id=int(b),class_id=int(c),class_name=names[int(c)]) for b,c in zip(a['branch_ids'],labels)])
        counts=export_skeletons(destination/'precomputed_skeletons',graph,branches,lut,offset,name)
        info=json.loads((destination/'precomputed_skeletons/info').read_text());edge_count=0
        for label,expected in counts.items():
            sk=Skeleton.from_precomputed((destination/'precomputed_skeletons'/label).read_bytes(),segid=int(label),
                vertex_attributes=info['vertex_attributes'])
            assert len(sk.vertices)==expected['vertices'] and len(sk.edges)==expected['edges']
            assert np.all(getattr(sk,name)==int(label))
            edge_count+=len(sk.edges)
        assert edge_count==len(graph['edges'])
        write_json(destination/'class_legend.json',dict(attribute=name,offset_xyz_nm=offset,
            classes=[dict(id=c,name=names[c],color=colors[c]) for c in names],
            source='precomputed_skeletons',kind='Skeleton geometry only; no dense segmentation'))
        export_result[name]=counts
    save_arrays(root/'classified_graph.npz',**attributed)
    check=load_arrays(root/'classified_graph.npz')
    for key in ['vertices','edges','radius','branch']:assert np.array_equal(check[key],graph[key])
    for name in export_result:
        lut=np.r_[0,a[name]];assert np.array_equal(check[name],lut[graph['branch']])
    write_json(root/'artifact_validation.json',dict(frozen_sha256=result['frozen_sha256'],
        classified_graph_sha256=sha(root/'classified_graph.npz'),exports=export_result,
        graph_geometry_unchanged=True,node_attributes_checked=True,precomputed_readback=True,
        per_variant_edge_count=len(graph['edges']),junction_nodes_with_owner_zero=int(np.sum(graph['branch']==0)),
        dense_segmentation_generated=False,scope='Graph attributes and standalone precomputed skeletons only. Shared junctions with owner zero retain label zero in the graph; per-class skeleton displays include junction endpoints.'))
    print(json.dumps(dict(stage='artifacts_complete',output=str(root),segmentation=False)),flush=True)


def verify(args):
    """Verify complete geometry and unique edge coverage in saved skeletons."""
    from cloudvolume import Skeleton
    root=args.output;result,a=frozen(root)
    graph=load_arrays(root/'graph/graph.npz');branches=json.loads((root/'graph/branches.json').read_text())
    n=len(graph['vertices']);offset=np.array([282112.,245760.,316160.])
    def keys(edges):
        edges=np.sort(np.asarray(edges,dtype=np.int64),axis=1)
        return edges[:,0]*n+edges[:,1]
    expected_keys=np.sort(keys(graph['edges']));assert len(np.unique(expected_keys))==len(expected_keys)
    for name in ['initial_k2','initial_k3','hierarchy_k2','hierarchy_k3']:
        directory=root/name/'precomputed_skeletons';info=json.loads((directory/'info').read_text())
        actual=[]
        for label in np.unique(a[name]):
            ids=np.unique(np.concatenate([np.asarray(b['nodes'],dtype=np.int64) for b in branches if a[name][b['id']-1]==label]))
            sk=Skeleton.from_precomputed((directory/str(int(label))).read_bytes(),segid=int(label),vertex_attributes=info['vertex_attributes'])
            assert np.array_equal(sk.vertices,(graph['vertices'][ids,::-1]+offset).astype(np.float32))
            assert np.array_equal(sk.radii,graph['radius'][ids].astype(np.float32))
            assert np.all(getattr(sk,name)==label)
            actual.append(keys(ids[sk.edges]))
        assert np.array_equal(np.sort(np.concatenate(actual)),expected_keys),f'Edge partition differs: {name}'
    report=json.loads((root/'artifact_validation.json').read_text())
    report.update(precomputed_coordinates_and_radii_exact=True,precomputed_edges_partition_graph_exactly=True)
    write_json(root/'artifact_validation.json',report)
    print(json.dumps(dict(stage='verified',skeleton_files=15,edge_partition_exact=True,coordinates_and_radii_exact=True)),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['prepare','fit','evaluate','artifacts','verify'])
    p.add_argument('--output',type=Path,default=OUTPUT);args=p.parse_args()
    globals()[args.mode](args)


if __name__=='__main__':main()
