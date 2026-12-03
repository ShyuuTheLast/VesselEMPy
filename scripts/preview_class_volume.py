#!/usr/bin/env python3
"""Create physical-coordinate slice previews of a projected class volume."""
import argparse
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    args=parser.parse_args();root=args.directory
    legend=json.loads((root/'class_legend.json').read_text())['classes']
    names={1:'Capillary-like',2:'Upper thick transverse',3:'Lower thick transverse',
           4:'Penetrating candidates',5:'Other noncapillary candidates'}
    ids=[0]+[int(c['id']) for c in legend]
    colors=['#ffffff']+[c.get('color','#888888') for c in legend]
    fig,axs=plt.subplots(1,3,figsize=(16,5.5))
    with h5py.File(root/'segmentation.h5','r') as f:
        ds=f['main'];spacing=np.asarray(ds.attrs['voxel_size_nm'])/1000
        for ax,fraction in zip(axs,[.25,.5,.75]):
            z=int(fraction*(ds.shape[0]-1));slab=ds[z]
            display=np.zeros(slab.shape,np.uint8)
            for i,value in enumerate(ids):display[slab==value]=i
            ax.imshow(display,cmap=ListedColormap(colors),vmin=0,vmax=len(ids)-1,
                interpolation='nearest',extent=[0,ds.shape[2]*spacing[2],ds.shape[1]*spacing[1],0])
            ax.set_title(f'Z = {z*spacing[0]:.1f} um');ax.set_xlabel('Local X (um)');ax.set_ylabel('Local Y (um)')
    fig.legend(handles=[Patch(color=c.get('color','#888888'),label=names.get(int(c['id']),c['name'])) for c in legend],
        loc='lower center',ncol=len(legend),fontsize=9)
    fig.suptitle('Classes projected into the original vessel mask\nExperimental geometric candidates; background and vessel boundaries preserved')
    fig.tight_layout(rect=[0,.09,1,.91])
    for extension in ['png','pdf']:fig.savefig(root/('classified_mask_slices.'+extension),dpi=200,bbox_inches='tight')
    plt.close(fig)


if __name__=='__main__':main()
