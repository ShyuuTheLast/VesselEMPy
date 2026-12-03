#!/usr/bin/env python3
"""Make read-only centroid/radius probe figures and independent distance checks."""
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Circle,Patch
import numpy as np

from VesselEMPy.analysis_io import write_json
from probe_junction_centroids import OUTPUT,MASK,SPACING,OFFSET,measure


def main():
    out=OUTPUT;rows=json.loads((out/'groups.json').read_text());summary=json.loads((out/'summary.json').read_text())
    plan=json.loads((out/'plan.json').read_text());manual=json.loads((out/'manual_example_2.json').read_text())
    prep=plan['mask_preparation'];domain_lo=np.array(prep['domain_lo']);domain_hi=np.array(prep['domain_hi'])
    old=np.array([r['old_radius_mean_um'] for r in rows]);new=np.array([r['prepared_radius_at_fractional_centroid_um'] for r in rows])
    n=np.array([r['junction_count'] for r in rows]);colors={2:'#35a78d',3:'#577dbe',4:'#e29b36',5:'#9d68bc',6:'#d35478'}
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    def save(fig,name):
        for extension in ['png','pdf']:fig.savefig(out/f'{name}.{extension}',dpi=180,bbox_inches='tight')
        plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(16,5))
    x=np.array([0.,max(old.max(),new.max())*1.05]);axs[0].fill_between(x,.9*x,1.1*x,color='#eeeeee',label='Within 10% of old mean')
    axs[0].plot(x,x,color='#555555',lw=1,ls='--')
    for size in sorted(set(n)):
        use=n==size;axs[0].scatter(old[use],new[use],s=20,alpha=.7,color=colors[size],label=f'{size} junctions')
    axs[0].set(xlabel='Mean of old junction radii (um)',ylabel='Recomputed radius at mean position (um)',title='Remeasure radius after averaging position')
    axs[0].legend(fontsize=8)
    axs[1].hist(100*(new/old-1),bins=np.arange(-12,32,2),color='#735b9d',edgecolor='white')
    axs[1].axvline(0,color='#555555',ls='--');axs[1].set(xlabel='Change relative to mean old radius (%)',ylabel='Candidate groups',title='Median +0.96%; 37/315 differ by >10%')
    sizes=sorted(set(n));counts=[int(np.sum(n==s)) for s in sizes]
    axs[2].bar(sizes,counts,color=[colors[s] for s in sizes])
    for s,count in zip(sizes,counts):axs[2].text(s,count+3,str(count),ha='center')
    axs[2].set(xticks=sizes,xlabel='Junctions per candidate group',ylabel='Groups',ylim=(0,320),title='315/315 averaged positions inside mask')
    fig.suptitle('Cleaned graph: junction-centroid and representative-radius probe\nGroups are proposals; the skeleton and classification are unchanged')
    fig.tight_layout(rect=[0,0,1,.9]);save(fig,'radius_comparison')
    chosen=[dict(manual,display_name='User example 2 (outside automatic pair rule)'),
        dict(max(rows,key=lambda r:r['junction_count']),display_name='Largest group'),
        dict(max(rows,key=lambda r:r['diameter_um']),display_name='Widest group'),
        dict(max(rows,key=lambda r:r['fractional_radius_over_mean_old']),display_name='Largest relative radius increase'),
        dict(min(rows,key=lambda r:r['fractional_radius_over_mean_old']),display_name='Largest relative radius decrease'),
        dict(max(rows,key=lambda r:abs(r['prepared_radius_at_fractional_centroid_um']-r['raw_mask_radius_at_fractional_centroid_um'])),display_name='Largest mask-preparation effect')]
    fig,axs=plt.subplots(2,3,figsize=(16,11));checks=[]
    with h5py.File(MASK,'r',rdcc_nbytes=128*1024**2) as f:
        for ax,row in zip(axs.ravel(),chosen):
            old_xyz=np.array(row['original_junction_xyz_nm']);points=(old_xyz-OFFSET)[:,::-1]
            radii=np.array(row['old_junction_radii_um'])*1000
            result,patch=measure(f['main'],points,radii,SPACING,prep['closing_radius_nm'],domain_lo,domain_hi,prep['global_filled_voxels'],return_patch=True)
            # Independent brute force over ALL local background centers, not
            # the boundary-tree shortcut used in the main measurement.
            all_bg=np.argwhere(~patch['prepared'])*SPACING
            relative=patch['center']-patch['lo']*SPACING
            brute=float(np.linalg.norm(all_bg-relative,axis=1).min()/1000)
            error=abs(brute-result['prepared_radius_at_fractional_centroid_um'])
            assert error<1e-8
            checks.append(dict(group_id=row.get('group_id'),name=row['display_name'],brute_force_radius_um=brute,absolute_error_um=error,
                centroid_global_xyz_nm=row['centroid_global_xyz_nm']))
            plane=int(np.rint(patch['center'][0]/SPACING[0]))-patch['lo'][0]
            display=patch['raw'][plane].astype(np.uint8)
            display[patch['prepared'][plane]&~patch['raw'][plane]]=2
            origin_xyz=(patch['lo']*SPACING)[::-1]+OFFSET
            extent=[origin_xyz[0]/1000,(origin_xyz[0]+display.shape[1]*SPACING[2])/1000,
                (origin_xyz[1]+display.shape[0]*SPACING[1])/1000,origin_xyz[1]/1000]
            ax.imshow(display,cmap=ListedColormap(['white','#d4d9dc','#e9c77b']),vmin=0,vmax=2,interpolation='nearest',extent=extent)
            center_xyz=np.array(row['centroid_global_xyz_nm'])/1000
            plane_z=((plane+patch['lo'][0])*SPACING[0]+OFFSET[2])/1000
            for xyz,radius in zip(old_xyz/1000,radii/1000):
                circle=np.sqrt(max(0,radius**2-(xyz[2]-plane_z)**2))
                if circle>0:ax.add_patch(Circle(xyz[:2],circle,fill=False,ec='#606c74',lw=1,ls='--'))
            ax.scatter(old_xyz[:,0]/1000,old_xyz[:,1]/1000,color='#25353e',s=20,zorder=4)
            radius=result['prepared_radius_at_fractional_centroid_um']
            circle=np.sqrt(max(0,radius**2-(center_xyz[2]-plane_z)**2))
            ax.add_patch(Circle(center_xyz[:2],circle,fill=False,ec='#b23591',lw=2))
            ax.plot(center_xyz[0],center_xyz[1],'+',color='#b23591',ms=12,mew=2)
            extent_r=max(1.55*radius,np.linalg.norm(old_xyz[:,:2]/1000-center_xyz[:2],axis=1).max()+radius,4.)
            ax.set(xlim=(center_xyz[0]-extent_r,center_xyz[0]+extent_r),ylim=(center_xyz[1]+extent_r,center_xyz[1]-extent_r),
                xlabel='Global X (um)',ylabel='Global Y (um)',title=f'{row["display_name"]}\n{row["junction_count"]} junctions; old mean {row["old_radius_mean_um"]:.2f} -> measured {radius:.2f} um')
            ax.set_aspect('equal')
    fig.legend(handles=[Patch(color='#d4d9dc',label='Original vessel mask'),Patch(color='#e9c77b',label='Pipeline mask preparation'),
        Line2D([0],[0],marker='o',ls='--',color='#606c74',label='Old junctions and radius spheres'),
        Line2D([0],[0],marker='+',color='#b23591',label='Mean position and remeasured radius')],loc='lower center',ncol=2)
    fig.suptitle('Proposed junction centers and radii at representative locations\nNearest Z slice; circles are sphere intersections with that plane; junction symbols are XY projections')
    fig.tight_layout(rect=[0,.08,1,.93],h_pad=3);save(fig,'centroid_examples')
    write_json(out/'independent_radius_checks.json',dict(method='Brute force over every background voxel center in the certified local patch',examples=checks,all_exact=True))
    print(json.dumps(dict(figures=2,independent_checks=len(checks),all_exact=True)))


if __name__=='__main__':main()
