#!/usr/bin/env python3
"""Rebuild the accepted five-class volume from the cleaned, frozen k=2 graph.

Uses the existing branch projection and class export implementations unchanged.
No fitting, skeletonization, mask preparation, or additional cleanup occurs.
"""
from VesselEMPy.research_paths import research_path
import argparse
import json
import os
from pathlib import Path
import resource
import sys
import threading
import time

import numpy as np
import psutil
from threadpoolctl import threadpool_limits
import yaml

from VesselEMPy.attributes import project_classes
from VesselEMPy.config import load_config
from VesselEMPy.io import digest_file,load_arrays,write_json
from VesselEMPy.pipeline import run
from VesselEMPy.analysis_io import table

PAPER=research_path('paper')
COMPARISON=PAPER/'analysis/cleaned_classification_k2_k3_2026-11-07'
CLEANUP=PAPER/'analysis/stud_cleanup_direct_2026-11-07'
OLD_RUN=research_path('shared') / 'pipeline-thinning/mouse_full_branch'
OLD_VOLUME=PAPER/'analysis/spatial_classification_2026-11-07/geometry_rules_trunks/volume'
OUTPUT=PAPER/'analysis/cleaned_classification_volume_2026-11-08'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUTPUT)
    args=parser.parse_args();out=args.output
    if out.exists():raise FileExistsError('Use a new output directory')
    out.mkdir(parents=True)
    started=time.perf_counter();stage=['prepare'];stop=threading.Event()
    def monitor():
        while not stop.wait(30):
            message=dict(stage=stage[0],elapsed_seconds=time.perf_counter()-started,
                rss_gib=psutil.Process().memory_info().rss/1024**3)
            write_json(out/'heartbeat.json',message)
            print(json.dumps(dict(heartbeat=message)),flush=True)
    thread=threading.Thread(target=monitor,daemon=True);thread.start()
    try:
        fit=json.loads((COMPARISON/'fit_results.json').read_text())
        assert digest_file(COMPARISON/'classification_fit.npz')==fit['frozen_sha256']
        for path,expected in fit['input_sha256'].items():assert digest_file(path)==expected
        cleanup=json.loads((CLEANUP/'report.json').read_text())
        assert digest_file(CLEANUP/'skeleton.npz')==cleanup['output_sha256']
        config=yaml.safe_load((OLD_RUN/'resolved-config.yaml').read_text())
        original_segment=dict(config['segment']);original_graph=dict(config['graph'])
        config['skeleton']['source']=str(CLEANUP/'skeleton.npz')
        config['skeleton']['format']='arrays'
        config['output']['directory']=str(out/'branch_run')
        # Resource bounds change; all scientific graph/projection settings remain.
        config['resources']=dict(max_memory_gib=56,reserve_memory_gib=8)
        config['segment']['workers']=8
        config['hpc'].update(cpus=8,mem_gib=64)
        config_path=out/'config.yaml';config_path.write_text(yaml.safe_dump(config,sort_keys=False))
        cfg=load_config(config_path)
        legend=json.loads((OLD_VOLUME/'class_legend.json').read_text());write_json(out/'class_legend.json',legend)
        names={c['id']:c['name'] for c in legend['classes']}
        with np.load(COMPARISON/'classification_fit.npz') as arrays:
            ids=arrays['branch_ids'];labels=arrays['hierarchy_k2'];quality=arrays['quality']
        assert np.array_equal(ids,np.arange(1,len(ids)+1))
        table(out/'branch_classes.csv',[dict(branch_id=int(b),class_id=int(c),class_name=names[int(c)],fit_eligible=int(q)) for b,c,q in zip(ids,labels,quality)])
        write_json(out/'plan.json',dict(classification='Frozen cleaned-skeleton initial-k2 hierarchy, five final classes.',
            classification_fit=str(COMPARISON/'classification_fit.npz'),fit_sha256=fit['frozen_sha256'],
            source_skeleton=str(CLEANUP/'skeleton.npz'),source_skeleton_sha256=cleanup['output_sha256'],
            old_branch_run=str(OLD_RUN),old_volume=str(OLD_VOLUME),
            scientific_graph_settings=original_graph,scientific_projection_settings=original_segment,
            resource_changes='64 GiB allocation; 56 GiB process limit and 8 GiB reserve; 8 workers as in the completed old run.',
            mask_policy='Original selected mask unchanged; rebuild branch ownership from cleaned graph, then map frozen class IDs.',
            postprocessing='No additional pruning, junction merging, mask repair, class-order dust or fitting.',
            precomputed_voxel_offset_xyz=[1102,960,247],implementation_sha256=digest_file(Path(__file__))))
        stage[0]='rebuild_graph';write_json(out/'status.json',dict(status='running',stage=stage[0]))
        with threadpool_limits(limits=2):run(cfg,target='graph')
        branch_run=out/'branch_run'
        expected=load_arrays(COMPARISON/'graph/graph.npz');actual=load_arrays(branch_run/'graph.npz')
        assert expected.keys()==actual.keys()
        for key in expected:assert np.array_equal(expected[key],actual[key]),f'Graph field differs: {key}'
        assert json.loads((branch_run/'branches.json').read_text())==json.loads((COMPARISON/'graph/branches.json').read_text())
        graph_hash=digest_file(branch_run/'graph.npz');del expected,actual
        write_json(out/'graph_verification.json',dict(exact_arrays=True,exact_branches=True,
            classification_graph_sha256=digest_file(COMPARISON/'graph/graph.npz'),projection_graph_sha256=graph_hash))
        stage[0]='branch_volume';write_json(out/'status.json',dict(status='running',stage=stage[0]))
        with threadpool_limits(limits=2):run(cfg,target='segment')
        stage[0]='class_volume_and_precomputed';write_json(out/'status.json',dict(status='running',stage=stage[0]))
        projection=project_classes(branch_run,out/'branch_classes.csv',out/'volume',attribute='vessel_class',
            precomputed=True,voxel_offset_xyz=(1102,960,247),expected_graph_sha256=graph_hash,legend=out/'class_legend.json')
        assert projection['selected_voxels']==228458601
        # Independent class counts from saved branch-volume counts.
        branch_report=json.loads((branch_run/'segmentation.json').read_text())
        counts={str(k):0 for k in names}
        for bid,count in branch_report['voxel_counts'].items():counts[str(int(labels[int(bid)-1]))]+=count
        assert counts==projection['voxel_counts']
        write_json(out/'validation.json',dict(graph_matches_frozen_fit=True,class_counts_match_branch_aggregation=True,
            selected_mask_voxels=projection['selected_voxels'],nonzero_outside_mask=projection['nonzero_outside_selection'],
            unassigned_mask_voxels=projection['unassigned_selected_voxels'],precomputed_cutouts_checked=len(projection['precomputed_readback_cutouts']),
            class_counts=counts,peak_rss_gib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**2))
        write_json(out/'status.json',dict(status='complete',seconds=time.perf_counter()-started,
            peak_rss_gib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**2,
            classified_volume=str(out/'volume/precomputed')))
        print(json.dumps(dict(stage='complete',seconds=time.perf_counter()-started,output=str(out/'volume/precomputed'))),flush=True)
    except Exception as exc:
        write_json(out/'status.json',dict(status='failed',stage=stage[0],error=str(exc)))
        raise
    finally:
        stop.set();thread.join(timeout=1)


if __name__=='__main__':main()
