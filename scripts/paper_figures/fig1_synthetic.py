"""Fig 1 input: a small synthetic vessel network (one trunk, capillaries branching twice)
written as an HDF5 mask, plus one VesselEMPy config per projected attribute.

Usage: python fig1_synthetic.py   (then run each written config with `VesselEMPy run`)
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import yaml

sys.path.insert(0, str(Path(__file__).parent))
from common import OUT, RUNS

SPACING = (500, 500, 500)  # ZYX nm, isotropic for a clean schematic
SHAPE = (90, 270, 260)  # 45 x 135 x 130 µm
# Capsules (start ZYX µm, end ZYX µm, radius µm), all in the plane z = 22 µm. Trunk along x;
# capillaries leave it and branch.
CAPSULES = [
    ((22, 20, -5), (22, 20, 135), 6.0),                                        # trunk through the volume
    ((22, 20, 35), (22, 55, 30), 2.2),                                         # hop 1
    ((22, 55, 30), (22, 80, 15), 1.9), ((22, 55, 30), (22, 85, 50), 1.9),      # hop 2
    ((22, 85, 50), (22, 115, 42), 1.6), ((22, 85, 50), (22, 112, 70), 1.6),    # hop 3
    ((22, 20, 95), (22, 52, 100), 2.2),                                        # hop 1
    ((22, 52, 100), (22, 85, 92), 1.9), ((22, 52, 100), (22, 78, 125), 1.9),   # hop 2
    ((22, 85, 92), (22, 118, 98), 1.6),                                        # hop 3
]


def capsule_mask():
    zz, yy, xx = np.meshgrid(*[np.arange(n) * s / 1e3 for n, s in zip(SHAPE, SPACING)], indexing='ij')
    p = np.stack([zz, yy, xx], -1)
    mask = np.zeros(SHAPE, bool)
    for a, b, r in CAPSULES:
        a, b = np.array(a, float), np.array(b, float)
        ab = b - a
        t = np.clip(((p - a) @ ab) / (ab @ ab), 0, 1)
        mask |= np.linalg.norm(p - (a + t[..., None] * ab), axis=-1) <= r
    return mask


def main():
    root = RUNS / 'synthetic'
    root.mkdir(parents=True, exist_ok=True)
    path = root / 'synthetic_network.h5'
    with h5py.File(path, 'w') as f:
        f.create_dataset('main', data=capsule_mask().astype(np.uint8), compression='gzip')
    base = dict(schema_version=1,
                input=dict(path=str(path), dataset='main', labels=[1], voxel_size_nm=list(SPACING)),
                skeleton=dict(method='thinning', thinning=dict(min_loop_perimeter_nm=0)),
                graph=dict(radius_clusters=2), resources=dict(max_memory_gib=8, reserve_memory_gib=1))
    first = None
    for attribute in ('branch', 'label', 'dist_from_largest', 'radius'):
        cfg = dict(base, output=dict(directory=str(root / attribute)), segment=dict(attribute=attribute))
        if first:
            cfg['skeleton'] = dict(cfg['skeleton'], source=str(root / first / 'skeleton.npz'))
        first = first or attribute
        (root / f'{attribute}.yaml').write_text(yaml.safe_dump(cfg, sort_keys=False))
        print(root / f'{attribute}.yaml')


if __name__ == '__main__':
    main()
