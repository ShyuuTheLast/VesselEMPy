#!/usr/bin/env python3
"""Compare preserved before/after class volumes without modifying either input."""
import argparse
import json
from pathlib import Path
import time

import h5py
import numpy as np

from VesselEMPy.io import write_json
from VesselEMPy.analysis_io import table


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--before',required=True,type=Path)
    parser.add_argument('--after',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args();out=args.output
    if out.exists():raise FileExistsError('Use a new comparison directory')
    out.mkdir(parents=True);start=time.perf_counter()
    old_report=json.loads((args.before/'projection.json').read_text())
    new_report=json.loads((args.after/'projection.json').read_text())
    for key in ['shape_zyx','spacing_zyx_nm','voxel_offset_xyz']:
        assert old_report[key]==new_report[key],key
    legend=json.loads((args.before/'class_legend.json').read_text())
    assert legend==json.loads((args.after/'class_legend.json').read_text())
    classes=legend['classes'];names={x['id']:x['name'] for x in classes}
    counts=np.zeros((6,6),np.int64);foreground=0;slabs=[]
    with h5py.File(args.before/'segmentation.h5','r') as before,h5py.File(args.after/'segmentation.h5','r') as after:
        old=before['main'];new=after['main'];assert old.shape==new.shape
        assert np.array_equal(old.attrs['voxel_size_nm'],new.attrs['voxel_size_nm'])
        for z in range(0,len(old),8):
            a=old[z:z+8];b=new[z:z+8]
            mask=a!=0;assert np.array_equal(mask,b!=0),'Vessel mask changed'
            assert a.max()<=5 and b.max()<=5
            joint=(a[mask]*6+b[mask]).astype(np.int64)
            counts+=np.bincount(joint,minlength=36).reshape(6,6)
            selected=int(mask.sum());changed=int(np.count_nonzero(a!=b));foreground+=selected
            slabs.append(dict(z_start=z,z_stop=min(z+8,len(old)),vessel_voxels=selected,changed_class_voxels=changed))
            if z%80==0:print(json.dumps(dict(stage='compare_volumes',z_complete=min(z+8,len(old)),z_total=len(old))),flush=True)
        assert foreground==old_report['selected_voxels']==new_report['selected_voxels']==228458601
        for c in names:
            assert int(counts[c].sum())==old_report['voxel_counts'][str(c)]
            assert int(counts[:,c].sum())==new_report['voxel_counts'][str(c)]
        table(out/'class_transitions.csv',[dict(before_id=i,before_name=names[i],after_id=j,after_name=names[j],voxels=int(counts[i,j])) for i in names for j in names])
        table(out/'changed_voxels_by_slab.csv',slabs)
        changed=int(counts.sum()-np.trace(counts))
        summary=dict(before=str(args.before),after=str(args.after),vessel_mask_identical=True,foreground_voxels=foreground,
            changed_class_voxels=changed,changed_class_fraction=changed/foreground,
            confusion_rows_before_columns_after=counts.tolist(),
            class_voxel_counts_before={str(c):int(counts[c].sum()) for c in names},
            class_voxel_counts_after={str(c):int(counts[:,c].sum()) for c in names},
            interpretation='Class changes are not anatomical accuracy. Same classifier/projection rules, refitted on the cleaned branch topology; no manual labels used here.',
            comparison_seconds=time.perf_counter()-start)
        write_json(out/'comparison.json',summary)
        plots(old,new,classes,new_report,out)
    print(json.dumps(dict(stage='comparison_complete',changed_voxels=changed,changed_percent=100*changed/foreground,seconds=time.perf_counter()-start)),flush=True)


def plots(old,new,classes,report,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch
    colors=['white']+[c['color'] for c in classes];cmap=ListedColormap(colors)
    names={1:'Capillary-like',2:'Upper thick transverse',3:'Lower thick transverse',4:'Penetrating candidate',5:'Other noncapillary candidate'}
    spacing=np.asarray(report['spacing_zyx_nm'])/1000
    offset=np.asarray(report['voxel_offset_xyz'])*np.asarray(report['spacing_zyx_nm'])[::-1]
    legend=[Patch(color=colors[c],label=names[c]) for c in names]
    def save(fig,name):
        for ext in ['png','pdf']:fig.savefig(out/f'{name}.{ext}',dpi=180,bbox_inches='tight')
        plt.close(fig)
    fig,axs=plt.subplots(2,3,figsize=(17,10))
    for j,fraction in enumerate([.25,.5,.75]):
        z=int(fraction*(len(old)-1))
        for i,(ds,title) in enumerate([(old,'Before cleanup'),(new,'After cleanup')]):
            axs[i,j].imshow(ds[z],cmap=cmap,vmin=0,vmax=5,interpolation='nearest',
                extent=[0,ds.shape[2]*spacing[2],ds.shape[1]*spacing[1],0])
            axs[i,j].set(title=f'{title}: local Z = {z*spacing[0]:.1f} um',xlabel='Local X (um)',ylabel='Local Y (um)')
    fig.legend(handles=legend,loc='lower center',ncol=3)
    fig.suptitle('Same five-class workflow before and after stud cleanup\nOriginal vessel mask and display colors preserved')
    fig.tight_layout(rect=[0,.09,1,.94],h_pad=4.0,w_pad=2.0);save(fig,'whole_volume_comparison')
    points=[[447142,383448,553300],[835163,434722,1011780],[1079226,308887,922904]]
    fig,axs=plt.subplots(3,2,figsize=(11,14));landmarks=[]
    for i,point in enumerate(points):
        local_um=(np.asarray(point)-offset)[::-1]/1000
        center=np.rint(local_um/spacing).astype(int);z,y,x=center;half=np.ceil(45/spacing[1:]).astype(int)
        y0=max(0,y-half[0]);y1=min(old.shape[1],y+half[0]+1);x0=max(0,x-half[1]);x1=min(old.shape[2],x+half[1]+1)
        images=[]
        for j,(ds,title) in enumerate([(old,'Before cleanup'),(new,'After cleanup')]):
            slab=ds[z,y0:y1,x0:x1];images.append(slab)
            axs[i,j].imshow(slab,cmap=cmap,vmin=0,vmax=5,interpolation='nearest',extent=[x0*spacing[2],x1*spacing[2],y1*spacing[1],y0*spacing[1]])
            axs[i,j].plot(local_um[2],local_um[1],'+',color='black',ms=10)
            axs[i,j].set(title=f'Example {i+1}: {title}; Z = {z*spacing[0]:.2f} um',xlabel='Local X (um)',ylabel='Local Y (um)')
        landmarks.append(dict(example=i+1,global_xyz_nm=point,nearest_voxel_zyx=center.tolist(),
            class_before_at_voxel=int(old[z,y,x]),class_after_at_voxel=int(new[z,y,x]),
            window_vessel_voxels=int(np.count_nonzero(images[0])),window_changed_class_voxels=int(np.count_nonzero(images[0]!=images[1]))))
    fig.legend(handles=legend,loc='lower center',ncol=3)
    fig.suptitle('User landmarks: matched single-slice class-volume views\nBlack + marks the requested coordinate; no mask edits')
    fig.tight_layout(rect=[0,.06,1,.94]);save(fig,'landmark_volume_comparison')
    write_json(out/'landmark_voxels.json',landmarks)


if __name__=='__main__':main()
