#!/usr/bin/env python3
"""Exploratory PA-versus-AV morphology analysis from existing MICrONS features.

Primary comparison: annotated penetrating arterioles (PA) vs ascending venules
(AV). PCVs enter only a separately reported secondary comparison. Features come
from our saved graph; How's labels are targets, not feature measurements.
No masks, EDT, skeletons, topology or production defaults are modified.
"""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import time

import numpy as np
from scipy.spatial import cKDTree
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, balanced_accuracy_score,
                             confusion_matrix, roc_auc_score)
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from analyze_morphology_by_annotation import (PAPER, SEED, col, read_table,
                                             sha, table, write_json)

SHAPE = ['length_um', 'straightness', 'opening_angle_mean_deg', 'radius_cv',
         'radius_iqr_fraction', 'end_radius_asymmetry',
         'continuation_angle_min_deg', 'continuation_angle_max_deg']
CALIBER = ['radius_median_um', 'radius_mean_um']
CONTEXT = ['neighbor_radius_ratio_min', 'neighbor_radius_ratio_max',
           'large_seed_hops_3p5', 'endpoint_degree_min', 'endpoint_degree_max']
FEATURE_SETS = {
    'radius_only': ['radius_median_um'],
    'intrinsic_shape_without_radius': SHAPE,
    'caliber_and_intrinsic_shape': CALIBER+SHAPE,
    'plus_graph_context': CALIBER+SHAPE+CONTEXT,
    'plus_orientation': CALIBER+SHAPE+CONTEXT+['y_axis_alignment'],
    'plus_orientation_and_position': CALIBER+SHAPE+CONTEXT+['y_axis_alignment', 'local_y_um'],
}
DESCRIPTORS = list(dict.fromkeys(CALIBER+SHAPE+CONTEXT+['y_axis_alignment','local_y_um']))
LOG_FEATURES = {'radius_median_um','radius_mean_um','length_um',
                'neighbor_radius_ratio_min','neighbor_radius_ratio_max','large_seed_hops_3p5'}


def spatial_groups(rows):
    xyz = np.array([[r['local_x_um'],r['local_y_um'],r['local_z_um']] for r in rows])
    xbin = np.clip((xyz[:,0]/(5144*.256)*6).astype(int),0,5)
    zbin = np.clip((xyz[:,2]/(624*1.28)*4).astype(int),0,3)
    return xyz,xbin+6*zbin


def match_pairs(rows, control_length=False):
    """Unique PA/AV pairs on radius, optionally also on path length."""
    radius = col(rows,'radius_median_um')
    length = col(rows,'length_um')
    pa = np.flatnonzero(col(rows,'annotation_type',object)=='PA')
    av = set(np.flatnonzero(col(rows,'annotation_type',object)=='AV').tolist())
    pairs = []
    for i in np.random.default_rng(SEED).permutation(pa):
        candidates = np.array(sorted(av),int)
        if not len(candidates):break
        dr = np.abs(np.log(radius[candidates]/radius[i]))
        dl = np.abs(np.log(length[candidates]/length[i]))
        valid = dr <= .1
        distance = dr/.1
        if control_length:
            valid &= dl <= .25
            distance = distance+dl/.25
        if not valid.any():continue
        distance[~valid] = np.inf
        j = int(candidates[np.argmin(distance)])
        av.remove(j)
        pairs.append((int(i),j))
    return pairs


def describe(rows, output):
    groups = col(rows,'annotation_type',object)
    summaries,effects,pair_rows = [],[],[]
    for subtype in ['PA','AV','PCV']:
        for feature in DESCRIPTORS:
            x = col(rows,feature)[groups==subtype]
            x = x[np.isfinite(x)]
            q = np.quantile(x,[.1,.25,.5,.75,.9])
            summaries.append(dict(subtype=subtype,feature=feature,n=len(x),
                                  p10=q[0],p25=q[1],median=q[2],p75=q[3],p90=q[4]))
    primary = [r for r in rows if r['annotation_type'] in ['PA','AV']]
    quality = [r for r in primary if r['length_um']>=8 and r['node_count']>=5]
    comparisons = [('PA_vs_AV','all_branches',primary),('PA_vs_AV','length_ge_8um',quality),
                   ('PA_vs_AV_PCV','all_branches',rows)]
    for control in [False,True]:
        pairs = match_pairs(quality,control_length=control)
        scope = 'radius_and_length_matched' if control else 'radius_matched'
        matched = [quality[i] for pair in pairs for i in pair]
        comparisons.append(('PA_vs_AV',scope,matched))
        for i,j in pairs:
            pair_rows.append(dict(scope=scope,pa_branch_id=int(quality[i]['branch_id']),
                                  av_branch_id=int(quality[j]['branch_id']),
                                  pa_radius_um=quality[i]['radius_median_um'],av_radius_um=quality[j]['radius_median_um'],
                                  pa_length_um=quality[i]['length_um'],av_length_um=quality[j]['length_um']))
    for comparison,scope,subset in comparisons:
        y = col(subset,'annotation_type',object)=='PA'
        for f in DESCRIPTORS:
            x = col(subset,f)
            good = np.isfinite(x)
            auc = roc_auc_score(y[good],x[good])
            effects.append(dict(comparison=comparison,scope=scope,feature=f,
                                pa_n=int(np.sum(good & y)),vein_n=int(np.sum(good & ~y)),
                                pa_median=float(np.nanmedian(x[y])),vein_median=float(np.nanmedian(x[~y])),
                                auc_increasing=float(auc),separation_auc=float(max(auc,1-auc)),
                                direction='higher_in_PA' if auc>=.5 else 'lower_in_PA'))
    table(output/'distribution_quantiles.csv',summaries)
    table(output/'univariate_effects.csv',effects)
    table(output/'matched_pairs.csv',pair_rows)
    return summaries,effects


def calculate_scores(y,p):
    c = confusion_matrix(y,p>=.5,labels=[0,1])
    return dict(n=len(y),pa_n=int(y.sum()),vein_n=int((~y).sum()),
                roc_auc=float(roc_auc_score(y,p)),
                pa_average_precision=float(average_precision_score(y,p)),
                pa_recall=float(c[1,1]/c[1].sum()),vein_recall=float(c[0,0]/c[0].sum()),
                balanced_accuracy=float(balanced_accuracy_score(y,p>=.5)),
                confusion_vein_pa=c.tolist())


def block_auc_interval(y,p,groups):
    """Descriptive cluster bootstrap of held-out scores, not animal uncertainty."""
    rng = np.random.default_rng(SEED)
    unique = np.unique(groups)
    au = []
    for _ in range(500):
        selected,counts = np.unique(rng.choice(unique,len(unique),replace=True),return_counts=True)
        weights = np.zeros(len(y))
        for g,n in zip(selected,counts):weights[groups==g]=n
        if len(np.unique(y[weights>0]))<2:continue
        au.append(roc_auc_score(y,p,sample_weight=weights))
    return np.quantile(au,[.025,.975]).tolist()


def probe(rows,output):
    results,predictions,fold_rows = [],[],[]
    for comparison,scope,subset in [
        ('PA_vs_AV','all_branches',[r for r in rows if r['annotation_type'] in ['PA','AV']]),
        ('PA_vs_AV','length_ge_8um',[r for r in rows if r['annotation_type'] in ['PA','AV'] and r['length_um']>=8 and r['node_count']>=5]),
        ('PA_vs_AV_PCV','all_branches',rows)]:
        y = col(subset,'annotation_type',object)=='PA'
        xyz,groups = spatial_groups(subset)
        splitter = StratifiedGroupKFold(n_splits=5,shuffle=True,random_state=SEED)
        oof = {model+'__'+name:np.full(len(y),np.nan) for model in ['logistic','boosted'] for name in FEATURE_SETS}
        fold_ids = np.full(len(y),-1,int)
        for fold,(train,test) in enumerate(splitter.split(xyz,y,groups=groups)):
            distance = cKDTree(xyz[test]).query(xyz[train])[0]
            removed = int(np.sum(distance<20))
            train = train[distance>=20]
            assert not set(groups[train]) & set(groups[test])
            assert len(np.unique(y[train]))==len(np.unique(y[test]))==2
            assert np.min(cKDTree(xyz[test]).query(xyz[train])[0])>=20
            fold_ids[test] = fold
            fold_rows.append(dict(comparison=comparison,scope=scope,fold=fold,
                                  train_n=len(train),train_pa=int(y[train].sum()),
                                  test_n=len(test),test_pa=int(y[test].sum()),
                                  removed_within_20um=removed,
                                  test_columns=sorted(set(groups[test].tolist()))))
            weights = np.where(y[train],.5*len(train)/y[train].sum(),.5*len(train)/(~y[train]).sum())
            for name,features in FEATURE_SETS.items():
                x = np.array([[r[f] for f in features] for r in subset])
                for j,f in enumerate(features):
                    if f in LOG_FEATURES:x[:,j]=np.log1p(x[:,j])
                for family in ['logistic','boosted']:
                    if family=='logistic':
                        model = make_pipeline(SimpleImputer(strategy='median'),StandardScaler(),
                                              LogisticRegression(C=1.,max_iter=2000,random_state=SEED))
                        fit_kw = {'logisticregression__sample_weight':weights}
                    else:
                        model = HistGradientBoostingClassifier(max_iter=100,max_leaf_nodes=5,
                                  learning_rate=.05,min_samples_leaf=20,l2_regularization=3.,
                                  early_stopping=False,random_state=SEED)
                        fit_kw = {'sample_weight':weights}
                    with threadpool_limits(limits=2):
                        model.fit(x[train],y[train],**fit_kw)
                        p = model.predict_proba(x[test])[:,1]
                    key = family+'__'+name
                    oof[key][test] = p
                    results.append(dict(comparison=comparison,scope=scope,result_type='fold',fold=fold,
                                        model=family,feature_set=name,**calculate_scores(y[test],p)))
        for key,p in oof.items():
            family,name = key.split('__')
            assert np.all(np.isfinite(p)) and np.all(fold_ids>=0)
            lower,upper = block_auc_interval(y,p,groups)
            results.append(dict(comparison=comparison,scope=scope,result_type='pooled_oof',fold=-1,
                                model=family,feature_set=name,**calculate_scores(y,p),
                                spatial_bootstrap_auc_lower=lower,spatial_bootstrap_auc_upper=upper))
        for i,r in enumerate(subset):
            predictions.append(dict(comparison=comparison,scope=scope,branch_id=int(r['branch_id']),
                                    annotation_type=r['annotation_type'],reference_pa=int(y[i]),
                                    fold=int(fold_ids[i]),spatial_column=int(groups[i]),
                                    **{k:float(v[i]) for k,v in oof.items()}))
    table(output/'heldout_predictions.csv',predictions)
    # Keep a fixed schema across fold and pooled records.
    scalar = []
    for r in results:
        scalar.append({k:r.get(k,'') for k in ['comparison','scope','result_type','fold','model','feature_set',
                       'n','pa_n','vein_n','roc_auc','pa_average_precision','pa_recall','vein_recall','balanced_accuracy',
                       'spatial_bootstrap_auc_lower','spatial_bootstrap_auc_upper']})
    table(output/'heldout_scores.csv',scalar)
    write_json(output/'heldout_scores.json',dict(results=results,folds=fold_rows,feature_sets=FEATURE_SETS,
               positive_label='PA; AV or AV+PCV is negative depending on comparison.',
               models={'logistic':'C=1, log1p positive skewed features, training-only median imputation and standardization, balanced training weights.',
                       'boosted':'100 iterations,5 leaves,learning_rate=.05,min_leaf=20,L2=3,no early stopping,balanced training weights.'},
               split='Five fixed grouped folds of 24 XZ columns spanning full Y; remove training centroids within 20 um of any held-out centroid. No hyperparameter search.',
               uncertainty='500 bootstrap replicates of spatial columns on pooled held-out scores; these intervals do not capture independent-vessel/animal uncertainty.',
               limitations=['Only one tissue volume; graph branches are correlated subdivisions, not independent biological vessels.',
                            'Same biological PA/AV may extend across columns. True whole-vessel holdout is unavailable; fragmented subset connected components are not vessel IDs.',
                            'Automatic anatomical correspondence and original graph branch definitions may contribute differences.',
                            'Shape-only features are invariant to rigid rotation/translation of the saved graph, but the original anisotropic sampling can affect their measurement.',
                            'Orientation relative to Y and local Y position are separate anatomical controls, not intrinsic morphology.',
                            '0.5 on balanced-weight models is a diagnostic threshold, not a calibrated probability.',
                            'PCVs represent only two biological veins; adding them can create an anatomical-territory confound.']))
    return results,fold_rows


def pilot_comparison(rows,pilot_path,output):
    lookup = {int(r['branch_id']):r for r in rows}
    pilot = read_table(pilot_path)
    retained = []
    for r in pilot:
        bid = int(r['branch_id'])
        if r['usable']!=1 or bid not in lookup:continue
        r = dict(r)
        r.update(annotation_type=lookup[bid]['annotation_type'],
                 radius_median_um=lookup[bid]['radius_median_um'],
                 shortlong_over_edt=r['xs_short_long_median_um']/r['cached_edt_median_um'],
                 ray_median_over_edt=r['xs_ray_median_median_um']/r['cached_edt_median_um'])
        retained.append(r)
    table(output/'cross_section_pilot_branches.csv',retained)
    comparisons=[]
    for f in ['median_elongation','shortlong_over_edt','ray_median_over_edt','xs_short_long_median_um']:
        subset=[r for r in retained if r['annotation_type'] in ['PA','AV']]
        y=col(subset,'annotation_type',object)=='PA'
        x=col(subset,f);w=col(subset,'sample_weight')
        comparisons.append(dict(feature=f,pa_n=int(y.sum()),av_n=int((~y).sum()),
                                pa_median_unweighted=float(np.median(x[y])),av_median_unweighted=float(np.median(x[~y])),
                                auc_increasing_unweighted=float(roc_auc_score(y,x)),
                                auc_increasing_stratum_weighted=float(roc_auc_score(y,x,sample_weight=w))))
    write_json(output/'cross_section_pilot_summary.json',dict(counts=dict(Counter(r['annotation_type'] for r in retained)),
               effects=comparisons,
               caveat='Only 16 PA and 54 AV in the usable pilot. Samples were selected by radius strata; weights account for that design, not exclusions or dependence between branches. Descriptive only; no A/V classifier fitted on this pilot.'))
    return comparisons


def plots(rows,effects,scores,output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    colors={'PA':'#bc4f3b','AV':'#3976a8','PCV':'#7b5ba7'}
    types=col(rows,'annotation_type',object)
    choices=[('radius_median_um','Median EDT radius (µm)',False),('length_um','Branch length (µm)',True),
             ('straightness','Straightness: chord / path',False),
             ('opening_angle_mean_deg','Mean junction opening angle (°)',False),
             ('continuation_angle_min_deg','Minimum end-continuation angle (°)',False),
             ('radius_cv','Within-branch radius CV',False)]
    fig,axes=plt.subplots(2,3,figsize=(12,7),layout='constrained')
    for ax,(f,label,log) in zip(axes.flat,choices):
        for t in ['PA','AV','PCV']:
            x=col(rows,f)[types==t];x=np.sort(x[np.isfinite(x)])
            ax.plot(x,np.arange(1,len(x)+1)/len(x),color=colors[t],lw=1.8,label=f'{t} (n={len(x)})')
        if log:ax.set_xscale('log')
        if f=='radius_cv':ax.set_xlim(0,.5)
        if f=='radius_median_um':ax.set_xlim(0,12)
        ax.set_xlabel(label);ax.set_ylabel('Cumulative branch fraction');ax.grid(alpha=.15)
    axes[0,0].legend(loc='lower right')
    fig.suptitle('Artery and vein morphology from our skeleton\nHow’s labels only identify comparison groups; counts are graph branches, not independent vessels',fontsize=13)
    for ext in ['png','pdf']:fig.savefig(output/f'morphology_distributions.{ext}',dpi=180)
    plt.close(fig)

    selected=[f for f in DESCRIPTORS if f not in ['local_y_um','y_axis_alignment','radius_mean_um','endpoint_degree_min','endpoint_degree_max']]
    fig,ax=plt.subplots(figsize=(11,7),layout='constrained')
    for offset,scope,color,name in [(-.25,'length_ge_8um','#777','Length ≥8 µm'),
                                  (0,'radius_matched','#3976a8','Also radius matched'),
                                  (.25,'radius_and_length_matched','#b65f31','Also radius + length matched')]:
        values=[next(e['separation_auc'] for e in effects if e['comparison']=='PA_vs_AV' and e['scope']==scope and e['feature']==f) for f in selected]
        ax.scatter(values,np.arange(len(selected))+offset,c=color,s=35,label=name)
    ax.set_yticks(range(len(selected)),selected);ax.invert_yaxis()
    ax.set_xlim(.48,.8);ax.axvline(.5,c='#999',ls='--',lw=1)
    ax.set_xlabel('Univariate separation AUC (direction selected descriptively; 0.5 = overlap)')
    ax.set_title('PA versus AV: do apparent differences survive size matching?\nMatching uses each branch once; no position or orientation included here')
    ax.legend(loc='lower right');ax.grid(axis='x',alpha=.15)
    for ext in ['png','pdf']:fig.savefig(output/f'controlled_morphology_effects.{ext}',dpi=180)
    plt.close(fig)

    fig,axes=plt.subplots(1,2,figsize=(13,6),layout='constrained')
    order=list(FEATURE_SETS)
    names=['Radius only','Intrinsic shape without radius','Caliber + intrinsic shape','+ graph context','+ Y orientation','+ Y orientation and position']
    for ax,scope in zip(axes,['all_branches','length_ge_8um']):
        for model,color,offset in [('logistic','#3976a8',-.12),('boosted','#b65f31',.12)]:
            chosen=[next(r for r in scores if r['comparison']=='PA_vs_AV' and r['scope']==scope and r['result_type']=='pooled_oof' and r['model']==model and r['feature_set']==f) for f in order]
            values=np.array([r['roc_auc'] for r in chosen])
            intervals=np.array([[r['spatial_bootstrap_auc_lower'],r['spatial_bootstrap_auc_upper']] for r in chosen])
            ax.errorbar(values,np.arange(len(order))+offset,
                        xerr=np.stack([values-intervals[:,0],intervals[:,1]-values]),
                        fmt='o',color=color,label=model,capsize=3)
        ax.set_yticks(range(len(order)),names);ax.invert_yaxis()
        ax.axvline(.5,c='#999',ls='--',lw=1);ax.set_xlim(.3,1)
        ax.set_xlabel('ROC AUC: pooled spatially held-out predictions')
        ax.set_title('All branches' if scope=='all_branches' else 'Branches ≥8 µm, ≥5 nodes')
        ax.legend();ax.grid(axis='x',alpha=.15)
    fig.suptitle('PA versus AV: exploratory prediction from morphology\nIntervals resample spatial columns, not independent biological vessels; no tuning',fontsize=13)
    for ext in ['png','pdf']:fig.savefig(output/f'spatial_holdout_comparison.{ext}',dpi=180)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--features',type=Path,default=PAPER/'analysis/morphology_annotation_2026-11-07/branch_features.csv')
    parser.add_argument('--pilot',type=Path,default=PAPER/'analysis/radius_methods_2026-11-07/pilot_branches.csv')
    parser.add_argument('--output',type=Path,default=PAPER/'analysis/artery_vein_morphology_2026-11-07')
    args=parser.parse_args()
    start=time.perf_counter()
    args.output.mkdir(parents=True,exist_ok=True)
    if (args.output/'summary.json').exists():raise FileExistsError('Use a new output directory for a completed rerun.')
    hashes={str(p):sha(p) for p in [args.features,args.pilot]}
    rows=[r for r in read_table(args.features) if r['annotation_type'] in ['PA','AV','PCV']]
    assert len({r['branch_id'] for r in rows})==len(rows)
    assert Counter(r['annotation_type'] for r in rows)=={'PA':135,'AV':575,'PCV':147}
    for name,features in FEATURE_SETS.items():
        assert not any('reference' in f or 'annotation' in f for f in features)
        if name in ['radius_only','intrinsic_shape_without_radius','caliber_and_intrinsic_shape','plus_graph_context']:
            assert not any(f.startswith('local_') or 'alignment' in f for f in features)
    table(args.output/'branch_features.csv',rows)
    distributions,effects=describe(rows,args.output)
    print(json.dumps(dict(stage='descriptive',seconds=time.perf_counter()-start,
                          counts=dict(Counter(r['annotation_type'] for r in rows)))),flush=True)
    scores,folds=probe(rows,args.output)
    pilot=pilot_comparison(rows,args.pilot,args.output)
    plots(rows,effects,scores,args.output)
    unchanged={p:sha(Path(p))==h for p,h in hashes.items()}
    assert all(unchanged.values())
    summary=dict(created_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
                 counts=dict(Counter(r['annotation_type'] for r in rows)),
                 quality_counts=dict(Counter(r['annotation_type'] for r in rows if r['length_um']>=8 and r['node_count']>=5)),
                 primary_descriptive_effects=[r for r in effects if r['comparison']=='PA_vs_AV'],
                 heldout_scores=[r for r in scores if r['result_type']=='pooled_oof'],
                 cross_section_pilot=pilot,input_sha256=hashes,inputs_unchanged=unchanged,
                 script_sha256=sha(Path(__file__)),
                 parent_feature_script_sha256=sha(Path(__file__).with_name('analyze_morphology_by_annotation.py')),
                 total_seconds=time.perf_counter()-start,
                 slurm={k:os.getenv(k) for k in ['SLURM_JOB_ID','SLURM_CPUS_PER_TASK','SLURM_MEM_PER_NODE']},
                 matching_controls={'radius':'one-to-one unique PA/AV, |log(radius ratio)|<=0.1; length>=8 um and >=5 nodes',
                                    'radius_and_length':'also |log(length ratio)|<=0.25; deterministic nearest eligible match'},
                 conclusions_status='Exploratory anatomy association in one volume; no production classifier, causal attribution, or generalizable artery/vein identification claim.')
    write_json(args.output/'summary.json',summary)
    write_json(args.output/'validation.json',dict(input_feature_rows_unique=len(rows),
               label_counts_match_parent=True,intrinsic_feature_sets_exclude_position_and_orientation=True,
               fold_train_test_spatial_columns_disjoint=True,train_test_centroid_min_distance_um=20,
               every_scored_branch_has_one_oof_prediction_per_model=True,
               input_files_unchanged=unchanged,minimum_fold_test_pa=min(f['test_pa'] for f in folds)))
    print(json.dumps(dict(stage='complete',seconds=summary['total_seconds'],
                          scores=[dict(comparison=r['comparison'],scope=r['scope'],model=r['model'],
                                       feature_set=r['feature_set'],auc=r['roc_auc']) for r in summary['heldout_scores']])),flush=True)


if __name__=='__main__':main()
