#!/usr/bin/env python3
"""Experimental, annotation-free vessel groups from shape and spatial context.

The requested hierarchy is imposed explicitly; these are candidate classes, not
automatically established arterial/venous identities. Freeze fits before overlays.
"""
from VesselEMPy.research_paths import research_path
from VesselEMPy.morphology import spatial_feature_matrix as matrix, spatial_hierarchy as hierarchy
import argparse
from collections import Counter
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np
from threadpoolctl import threadpool_limits

from VesselEMPy.analysis_io import read_table, col, write_json
from VesselEMPy.analysis_io import sha, table
from VesselEMPy.morphology import standardize
from VesselEMPy.morphology import branch_axes, orientation_block

ROOT = Path(__file__).resolve().parents[1]
PAPER = research_path('paper')
FEATURE_FILE = PAPER/'analysis/morphology_annotation_2026-11-07/branch_features.csv'
RUN = research_path('shared') / 'pipeline-thinning/mouse_full_branch'
OUTPUT = PAPER/'analysis/spatial_classification_2026-11-07'
FEATURES = ['log_radius_median','log_length','straightness','log1p_radius_cv',
    'log1p_end_radius_asymmetry','opening_angle','min_continuation_angle',
    'max_continuation_angle','log_mean_over_median_radius','log1p_radius_iqr_fraction',
    'endpoint_degree_min','endpoint_degree_max','log_min_neighbor_radius_ratio',
    'log_max_neighbor_radius_ratio']
CLASSES = {1:'capillary_like',2:'upper_transverse_noncapillary_candidate',
           3:'lower_transverse_noncapillary_candidate',4:'penetrating_noncapillary_candidate'}
COLORS = {1:'#9ba9ae',2:'#e29b36',3:'#9d68bc',4:'#35a78d',5:'#577dbe'}






def fit(args):
    from sklearn.metrics import adjusted_rand_score
    start = time.perf_counter();args.output.mkdir(parents=True,exist_ok=True)
    if (args.output/'classification_fit.npz').exists():raise FileExistsError('Preserve existing frozen fit; use a new directory')
    plan = dict(primary='all_morphology_orientation_xyz',features=FEATURES,
        stage1='Two-component Gaussian mixture; component with higher measured median radius is a noncapillary candidate.',mixture=args.mixture,
        stage2='Within candidates: two-cluster log-radius/absolute-Y-direction subdivision, followed by a Y split of the transverse group.',
        intended_classes=CLASSES,axis='Y is explicitly chosen as the depth/penetration proxy for this MICrONS crop; not a reconstructed cortical surface.',
        normalization='Per-volume median imputation and z scores fitted on eligible branches. Morphology block total variance 8, undirected orientation tensor variance 2, XYZ standardized coordinates total variance 3 (Y-only control variance 1).',
        fit_quality='length>=7.68 um and >=5 nodes; predict all original branches, flag those excluded from fitting',
        excluded='How labels; original caliber class; hops to class/threshold seeds; algebraic diameter/cylinder-volume duplicates; constant whole-network totals',
        controls=['geometry8_orientation','all_morphology_orientation','all_morphology_orientation_y','all_morphology_orientation_xyz'],
        uncertainty='Mixture responsibilities are geometric model scores, not calibrated anatomical probabilities; quality and scores are exported separately.',
        limitations='A four-class hierarchy is requested and imposed; class count is not discovered. Upper/lower/transverse/penetrating are geometric candidate descriptions, not artery/vein identity. Branches are correlated fragments.',
        annotation_use='Evaluate only after all fits, class mapping and outputs are frozen. Never choose the primary variant using How agreement.')
    if args.mixture=='tied_size_init':
        plan['followup_reason']='The initial unconstrained full-covariance fit separated short/terminal fragments with nearly identical radius medians; anatomical overlays confirmed the failure. This exploratory follow-up shares covariance across components, regularizes it at 0.05, and initializes centers using within-volume log-radius KMeans. All listed features still participate in fitting. No human labels set centers, weights, covariance, thresholds, or feature selection.'
    if args.mixture=='weighted_kmeans':
        plan.update(stage1='Size-prioritized KMeans2, initialized by per-volume log-radius KMeans; higher-median-radius group is noncapillary-like.',
            normalization='Size log-radius variance 4; remaining morphology block variance 1; undirected orientation block variance 1; spatial block variance 1 (XYZ or Y). This is an explicit geometry rule, not equal influence per column.',
            uncertainty='Distance-based scores expit((d_cap^2-d_noncap^2)/2) are not calibrated anatomical probabilities.',
            followup_reason='Both Gaussian mixtures primarily split short/terminal fragments instead of size populations. A size-prioritized rule implements the requested capillary-like versus noncapillary-like interpretation directly. Weight 4 is fixed before annotation evaluation; the contextual blocks can adjust the radius partition without allowing numerous correlated shape columns to dominate it. This remains exploratory, with no claim of discovering biological types.')
    if args.separate_trunks:
        plan.update(stage2='Fit orientation and radius subdivisions independently within noncapillary candidates. Axial -> penetrating-like; thicker transverse -> upper/lower by Y. Keep other transverse candidates as class 5.',
            subdivision_reason='The initial four-class hierarchy assigned all transverse noncapillary candidates to upper/lower groups, including many small intermediate branches. The requested upper/lower thick trunks need an additional relative-size split and a residual category; this is a geometry-defined rule, not annotation-trained labeling.')
    write_json(args.output/'analysis_plan.json',plan)
    rows = read_table(FEATURE_FILE)
    ids = col(rows,'branch_id',int);assert np.array_equal(ids,np.arange(1,len(rows)+1))
    raw = matrix(rows)
    good = (col(rows,'length_um')>=7.68)&(col(rows,'node_count')>=5)
    z,prep = standardize(raw,np.flatnonzero(good))
    axes = branch_axes(ids, RUN.parent/'mouse_full_caliber');ob,oprep = orientation_block(axes['chord_axis'],np.flatnonzero(good))
    xyz = np.c_[col(rows,'local_z_um'),col(rows,'local_y_um'),col(rows,'local_x_um')]
    pos,pprep = standardize(xyz,np.flatnonzero(good))
    x8 = z[:,:8];xall = z*np.sqrt(8/len(FEATURES))
    matrices = dict(geometry8_orientation=np.c_[x8,np.sqrt(2)*ob],
        all_morphology_orientation=np.c_[xall,np.sqrt(2)*ob],
        all_morphology_orientation_y=np.c_[xall,np.sqrt(2)*ob,pos[:,1]],
        all_morphology_orientation_xyz=np.c_[xall,np.sqrt(2)*ob,pos])
    if args.mixture=='weighted_kmeans':
        x8=np.c_[2*z[:,0],z[:,1:8]/np.sqrt(7)]
        xall=np.c_[2*z[:,0],z[:,1:]/np.sqrt(len(FEATURES)-1)]
        matrices=dict(geometry8_orientation=np.c_[x8,ob],all_morphology_orientation=np.c_[xall,ob],
            all_morphology_orientation_y=np.c_[xall,ob,pos[:,1]],
            all_morphology_orientation_xyz=np.c_[xall,ob,pos/np.sqrt(3)])
    radius = col(rows,'radius_median_um');align = np.abs(axes['chord_axis'][:,1]);depth = xyz[:,1]
    arrays = dict(branch_ids=ids,quality=good,morphology_raw=raw,morphology_z=z,position_zyx_um=xyz,
        position_z=pos,orientation_block=ob,chord_axis=axes['chord_axis'],y_alignment=align)
    results = {}
    with threadpool_limits(limits=2):
        for name,x in matrices.items():
            labels,p,margin,details = hierarchy(x,good,radius,align,depth,mixture=args.mixture,separate_trunks=args.separate_trunks)
            arrays[name+'_class'] = labels;arrays[name+'_noncapillary_score'] = p
            arrays[name+'_direction_margin'] = margin;results[name] = details
            print(json.dumps(dict(stage='fit',variant=name,counts=details['branch_counts'],converged=details['fit_converged'])),flush=True)
        primary = plan['primary'];stability = []
        for seed in [17,29,71]:
            subsample = np.zeros(len(rows),bool)
            candidate = np.flatnonzero(good)
            use = np.random.default_rng(seed).choice(candidate,int(.8*len(candidate)),replace=False)
            subsample[use] = True
            sz,_ = standardize(raw,use);sp,_ = standardize(xyz,use);so,_ = orientation_block(axes['chord_axis'],use)
            x = np.c_[sz*np.sqrt(8/len(FEATURES)),np.sqrt(2)*so,sp]
            if args.mixture=='weighted_kmeans':
                x=np.c_[2*sz[:,0],sz[:,1:]/np.sqrt(len(FEATURES)-1),so,sp/np.sqrt(3)]
            lab,_,_,details = hierarchy(x,subsample,radius,align,depth,mixture=args.mixture,separate_trunks=args.separate_trunks)
            arrays[f'resample_{seed}_class'] = lab
            ref = arrays[primary+'_class']
            stability.append(dict(seed=seed,binary_ari=float(adjusted_rand_score(ref[good]>1,lab[good]>1)),
                four_class_ari=float(adjusted_rand_score(ref[good],lab[good])),exact_semantic_agreement=float(np.mean(ref[good]==lab[good])),
                fit_converged=details['fit_converged']))
    np.savez_compressed(args.output/'classification_fit.npz',**arrays)
    export_rows = []
    for i,bid in enumerate(ids):
        label = int(arrays[primary+'_class'][i]);score = float(arrays[primary+'_noncapillary_score'][i])
        export_rows.append(dict(branch_id=int(bid),class_id=label,class_name=CLASSES[label],
            fit_eligible=int(good[i]),noncapillary_model_score=score,
            binary_model_ambiguous=int(.25<score<.75),direction_margin=float(arrays[primary+'_direction_margin'][i])))
    table(args.output/'branch_classes.csv',export_rows)
    write_json(args.output/'class_legend.json',{'classes':[dict(id=k,name=v,color=COLORS[k]) for k,v in CLASSES.items()],
        'zero':'background in volume; unowned junction in the sparse branch attribute',
        'interpretation':'Experimental geometric groups; upper/lower are small/large local Y. Not confirmed artery/vein identities.'})
    write_json(args.output/'fit_results.json',dict(plan=plan,variants=results,preprocess=prep,
        position_preprocess=pprep,orientation_preprocess=oprep,resampling=stability,
        eligible=int(good.sum()),all_branches=len(rows),seconds=time.perf_counter()-start,
        zero_chord_pca_fallback_ids=axes['zero_chord_pca_fallback_ids'],
        frozen_sha256=sha(args.output/'classification_fit.npz'),table_sha256=sha(args.output/'branch_classes.csv'),
        input_sha256={str(p):sha(p) for p in [FEATURE_FILE,RUN/'graph.npz',RUN/'branches.json']},script_sha256=sha(Path(__file__))))
    print(json.dumps(dict(stage='fit_complete',seconds=time.perf_counter()-start,stability=stability)),flush=True)


def evaluate(args):
    global CLASSES
    from sklearn.metrics import confusion_matrix
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    result = json.loads((args.output/'fit_results.json').read_text())
    CLASSES = {int(k):v for k,v in result['plan']['intended_classes'].items()}
    assert sha(args.output/'classification_fit.npz') == result['frozen_sha256']
    assert sha(FEATURE_FILE) == result['input_sha256'][str(FEATURE_FILE)]
    a = np.load(args.output/'classification_fit.npz')
    rows = read_table(FEATURE_FILE);groups = np.array([r['annotation_group'] for r in rows]);types = np.array([r['annotation_type'] for r in rows])
    good = a['quality'];known = good&np.isin(groups,['capillary','major','transition_terminal'])
    primary = result['plan']['primary'];scores=[];profiles=[];subtypes=[]
    for name in result['variants']:
        labels = a[name+'_class'];pred=labels>1;y=groups!='capillary'
        tn,fp,fn,tp = confusion_matrix(y[known],pred[known],labels=[0,1]).ravel()
        scores.append(dict(variant=name,n=int(known.sum()),capillary_recall=float(tn/(tn+fp)),noncapillary_recall=float(tp/(tp+fn)),
            balanced_accuracy=float((tn/(tn+fp)+tp/(tp+fn))/2),noncapillary_precision=float(tp/(tp+fp)),tn=int(tn),fp=int(fp),fn=int(fn),tp=int(tp),
            major_recall=float(pred[good&(groups=='major')].mean()),transition_recall=float(pred[good&(groups=='transition_terminal')].mean())))
        for c in CLASSES:
            m=labels==c
            profiles.append(dict(variant=name,class_id=c,class_name=CLASSES[c],branches=int(m.sum()),eligible=int((m&good).sum()),
                radius_median_um=float(np.median(col(rows,'radius_median_um')[m])),length_median_um=float(np.median(col(rows,'length_um')[m])),
                y_alignment_median=float(np.median(a['y_alignment'][m])),depth_median_um=float(np.median(a['position_zyx_um'][m,1])),
                depth_p10_um=float(np.percentile(a['position_zyx_um'][m,1],10)),depth_p90_um=float(np.percentile(a['position_zyx_um'][m,1],90)),
                capillary=int((m&known&(groups=='capillary')).sum()),major=int((m&known&(groups=='major')).sum()),transition=int((m&known&(groups=='transition_terminal')).sum())))
            if name==primary:
                for t in np.unique(types):
                    subset=good&(types==t)
                    subtypes.append(dict(class_id=c,class_name=CLASSES[c],annotation_type=t,
                        count=int((m&subset).sum()),fraction_of_subtype=float(m[subset].mean()) if subset.any() else None))
    table(args.output/'binary_comparison.csv',scores);table(args.output/'class_profiles.csv',profiles);table(args.output/'subtype_composition.csv',subtypes)
    write_json(args.output/'evaluation.json',dict(primary=primary,cohort=int(known.sum()),binary=scores,profiles=profiles,subtypes=subtypes,
        interpretation='Reference labels evaluate the fixed geometric hierarchy. There are no independent upper/lower-trunk labels; compare spatial morphology and reference subtypes without treating them as equivalent definitions.',
        frozen_sha256=result['frozen_sha256']))
    labels=a[primary+'_class'];pos=a['position_zyx_um'];radius=col(rows,'radius_median_um');alignment=a['y_alignment']
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    names={1:'Capillary-like',2:'Upper thick transverse',3:'Lower thick transverse',4:'Penetrating candidates',5:'Other noncapillary candidates'}
    if 5 not in CLASSES:names.update({2:'Upper transverse candidates',3:'Lower transverse candidates'})
    handles=[Line2D([0],[0],marker='o',linestyle='',color=COLORS[c],label=names[c]) for c in CLASSES]
    def save(fig,name):
        fig.savefig(args.output/(name+'.png'),dpi=180,bbox_inches='tight');fig.savefig(args.output/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(16,5))
    for c in CLASSES:
        m=labels==c
        axs[0].scatter(pos[m,2],pos[m,1],c=COLORS[c],s=3 if c==1 else 7,alpha=.25 if c==1 else .65,rasterized=True)
        axs[1].scatter(pos[m,1],radius[m],c=COLORS[c],s=3,alpha=.35,rasterized=True)
        axs[2].scatter(alignment[m],radius[m],c=COLORS[c],s=3,alpha=.35,rasterized=True)
    axs[0].set(xlabel='Local X (um)',ylabel='Local Y (um)',title='Branch centroids');axs[0].invert_yaxis();axs[0].set_aspect('equal')
    axs[1].set(xlabel='Local Y (um)',ylabel='Median radius (um)',yscale='log',title='Position and size')
    axs[2].set(xlabel='Absolute Y direction',ylabel='Median radius (um)',yscale='log',title='Orientation and size')
    fig.legend(handles=handles,loc='lower center',ncol=len(CLASSES));fig.suptitle('Experimental geometry + orientation + position hierarchy; no annotation training')
    fig.tight_layout(rect=[0,.07,1,.94]);save(fig,'classification_profiles')
    # Project the original polyline geometry for review, without changing it.
    with np.load(RUN/'graph.npz') as graph:vertices=graph['vertices']/1000.
    branches=json.loads((RUN/'branches.json').read_text())
    polylines=[]
    for b in branches:
        nodes=np.array(b['nodes'],int);take=np.unique(np.r_[np.arange(0,len(nodes),8),len(nodes)-1]);polylines.append(vertices[nodes[take]])
    fig,axs=plt.subplots(1,3,figsize=(17,7))
    for ax,dims,title in zip(axs,[(2,1),(0,1),(2,0)],['X–Y projection','Z–Y projection','X–Z projection']):
        for c in CLASSES:
            subset=[poly[:,dims] for poly,l in zip(polylines,labels) if l==c]
            ax.add_collection(LineCollection(subset,colors=COLORS[c],linewidths=.25 if c==1 else .9,alpha=.17 if c==1 else .8,rasterized=True))
        ax.autoscale();ax.set_aspect('equal');ax.set_title(title);ax.set_xlabel('XYZ'[2-dims[0]]+' (um)');ax.set_ylabel('XYZ'[2-dims[1]]+' (um)')
        if dims[1]==1:ax.invert_yaxis()
    fig.legend(handles=handles,loc='lower center',ncol=len(CLASSES));fig.suptitle('Candidate classes on the original skeleton; upper/lower refer to local Y')
    fig.tight_layout(rect=[0,.09,1,.94]);save(fig,'classified_skeleton')
    fig,ax=plt.subplots(figsize=(10,5));ts=['capillary','PA','AV','PCV','ACT','CVT','terminalPA','terminalAV','terminalPCV','deepCVT']
    bottom=np.zeros(len(ts))
    for c in CLASSES:
        h=np.array([np.mean(labels[good&(types==t)]==c) for t in ts]);ax.bar(np.arange(len(ts)),h,bottom=bottom,color=COLORS[c],label=names[c]);bottom+=h
    ax.set_xticks(np.arange(len(ts)),ts,rotation=30);ax.set_ylabel('Fraction of annotated branches');ax.legend(fontsize=8);ax.set_title('How subtypes overlaid after the geometric fit');fig.tight_layout();save(fig,'classification_reference_composition')
    print(json.dumps(dict(stage='evaluation_complete',scores=scores,primary_profiles=[r for r in profiles if r['variant']==primary])),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['fit','evaluate']);p.add_argument('--output',type=Path,default=OUTPUT);p.add_argument('--mixture',choices=['full','tied_size_init','weighted_kmeans'],default='full');p.add_argument('--separate-trunks',action='store_true');args=p.parse_args()
    if args.separate_trunks:
        CLASSES.update({2:'upper_thick_transverse_candidate',3:'lower_thick_transverse_candidate',5:'other_noncapillary_candidate'})
    if args.mode=='fit':fit(args)
    else:evaluate(args)


if __name__=='__main__':main()
