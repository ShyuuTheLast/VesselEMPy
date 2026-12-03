#!/usr/bin/env python3
"""Inspect this MICrONS cleanup at the user-reviewed example locations."""
from VesselEMPy.research_paths import research_path
import argparse
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np

from VesselEMPy.io import load_arrays, write_json


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('directory',type=Path)
    p.add_argument('--examples',type=Path,required=True)
    args=p.parse_args();root=args.directory
    report=json.loads((root/'report.json').read_text());assert report['status']=='complete'
    source=Path(report['source_skeleton']);data=load_arrays(source);clean=load_arrays(root/'skeleton.npz')
    with np.load(root/'node_mapping.npz') as f:old_to_new=f['old_to_new'];keep=f['original_node_ids']
    before_degree=np.bincount(data['edges'].ravel(),minlength=len(data['vertices']))
    after_degree=np.zeros(len(old_to_new),int)
    after_degree[keep]=np.bincount(clean['edges'].ravel(),minlength=len(keep))
    spacing=np.array([1280.,256.,256.]);offset=np.array([282112.,245760.,316160.])
    xyz=data['vertices'][:,::-1]+offset
    removed=old_to_new<0;edge_removed=removed[data['edges']].any(1)
    assert np.array_equal(clean['vertices'],data['vertices'][keep])
    assert np.array_equal(clean['radius'],data['radius'][keep])
    assert np.array_equal(clean['edges'],old_to_new[data['edges'][~edge_removed]])
    examples=json.loads((args.examples/'audit.json').read_text())
    source_branch_run=Path(examples['source_run'])
    branches={b['id']:b for b in json.loads((source_branch_run/'branches.json').read_text())}
    checks=[];plot_sites=[]
    for s in examples['sites']:
        nids=np.unique(np.concatenate([branches[b['branch_id']]['nodes'] for b in s['focus']]))
        rows=[]
        for b in s['focus']:
            ns=np.array(branches[b['branch_id']]['nodes']);tips=ns[[0,-1]][before_degree[ns[[0,-1]]]==1]
            interiors=ns[:-1] if before_degree[ns[0]]==1 else ns[1:] if before_degree[ns[-1]]==1 else ns
            rows.append(dict(original_branch_id=b['branch_id'],was_terminal=bool(len(tips)),
                original_nodes=len(ns),removed_nodes=int(removed[ns].sum()),
                terminal_removed=bool(len(tips) and removed[tips].all()),
                entire_terminal_chain_removed=bool(len(tips) and removed[interiors].all()),
                original_endpoint_nodes=ns[[0,-1]].tolist(),endpoint_degrees_after=after_degree[ns[[0,-1]]].tolist()))
        checks.append(dict(site=s['site'],branches=rows))
        plot_sites.append(dict(name=f"Example {s['site']}",nodes=nids,point=np.array(s['xyz_nm']),pad=24000.))
    group=max(json.loads((args.examples/'junction_group_geometry.json').read_text())['groups'],key=lambda g:g['junction_count'])
    gids=np.array(group['junction_ids']);current=gids[after_degree[gids]>2]
    group_check=dict(original_junction_count=len(gids),retained_nodes=int((~removed[gids]).sum()),
        remaining_junction_count=len(current),remaining_junctions=[dict(original_node_id=int(n),degree=int(after_degree[n]),global_xyz_nm=xyz[n].astype(int).tolist()) for n in current],
        original_true_junction_node=415206,true_junction_retained=bool(not removed[415206]),true_junction_degree_after=int(after_degree[415206]))
    contacts=json.loads((args.examples/'user_review_landmarks.json').read_text())
    known=next(x for x in contacts['points'] if x['label']=='known_mask_contact_artifact')
    ns=np.array(branches[known['exact_volume_branch']]['nodes'])
    group_check['known_mask_contact_original_branch']=known['exact_volume_branch']
    group_check['known_mask_contact_branch_nodes_retained']=bool((~removed[ns]).all())
    plot_sites.append(dict(name='User-reviewed stud clutter',nodes=gids,point=np.array([1451771,357728,484919]),pad=50000.))
    write_json(root/'example_validation.json',dict(examples=checks,stud_clutter=group_check,
        preserved_node_coordinates_radii_and_retained_edges=True,
        interpretation='Node IDs refer to the original skeleton. Degree two means a former junction is now an ordinary path node. The mask contact was not repaired.'))
    print(json.dumps(dict(examples=checks,stud_clutter=group_check),indent=2),flush=True)
    mask_path=research_path('shared') / 'mouse-full/mouse_full_lcc.h5'
    fig,axes=plt.subplots(4,2,figsize=(15,20))
    with h5py.File(mask_path,'r') as f:
        for row,s in enumerate(plot_sites):
            points=np.vstack([xyz[s['nodes']],s['point']]);low=points.min(0)-s['pad'];high=points.max(0)+s['pad']
            lo=np.maximum(0,np.floor((low-offset)[::-1]/spacing).astype(int))
            hi=np.minimum(f['main'].shape,np.ceil((high-offset)[::-1]/spacing).astype(int)+1)
            mask=f['main'][tuple(slice(a,b) for a,b in zip(lo,hi))]==1
            origin=(lo*spacing)[::-1]+offset;extent_xyz=((hi-lo)*spacing)[::-1]
            inside=((xyz>=low)&(xyz<=high)).all(1);es=inside[data['edges']].all(1)
            local_edges=data['edges'][es];red=edge_removed[es]
            junctions=np.flatnonzero(inside&(after_degree>2))
            for ax,(a,b,c) in zip(axes[row],[(0,1,2),(0,2,1)]):
                projection=mask.max(axis=2-c)
                ax.imshow(projection,cmap='Greys',vmin=0,vmax=3.5,origin='lower',interpolation='nearest',
                    extent=[origin[a]/1000,(origin[a]+extent_xyz[a])/1000,origin[b]/1000,(origin[b]+extent_xyz[b])/1000])
                for select,color,lw in [(~red,'#24775f',1.4),(red,'#df3765',1.5)]:
                    seg=xyz[local_edges[select]][:,:,[a,b]]/1000
                    ax.add_collection(LineCollection(seg,colors=color,linewidths=lw))
                ax.scatter(xyz[junctions,a]/1000,xyz[junctions,b]/1000,color='black',s=12,zorder=4)
                ax.scatter(s['point'][a]/1000,s['point'][b]/1000,color='#2363ba',marker='*',s=85,zorder=5)
                ax.set_xlim(low[a]/1000,high[a]/1000);ax.set_ylim(low[b]/1000,high[b]/1000)
                ax.set_aspect('equal');ax.set_xlabel('XYZ'[a]+' (global um)');ax.set_ylabel('XYZ'[b]+' (global um)')
                ax.set_title(s['name']+' — '+'XYZ'[a]+'XYZ'[b]+' mask projection')
    handles=[Line2D([0],[0],color='#24775f',lw=3,label='Retained skeleton'),
             Line2D([0],[0],color='#df3765',lw=3,label='Removed studs'),
             Line2D([0],[0],color='black',marker='o',ls='',label='Remaining junction'),
             Line2D([0],[0],color='#2363ba',marker='*',ls='',label='User location')]
    fig.legend(handles=handles,loc='lower center',ncol=4)
    fig.suptitle('Direct-distance stud cleanup, factor 2.0\nOriginal mask shown for context; no junction contraction or classification refit',fontsize=15)
    fig.tight_layout(rect=[0,.035,1,.97]);fig.savefig(root/'cleanup_examples.png',dpi=180)
    fig.savefig(root/'cleanup_examples.pdf');plt.close(fig)


if __name__=='__main__':main()
