#!/usr/bin/env python3
"""Compatibility wrapper for ``VesselEMPy prune-studs``."""
import argparse

from VesselEMPy.saved_cleanup import prune_saved_studs


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-run", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--offset-xyz-nm", nargs=3, type=float, default=[0, 0, 0])
    args = parser.parse_args(argv)
    return prune_saved_studs(args.source_run, args.output, offset_xyz_nm=args.offset_xyz_nm)


if __name__ == "__main__":
    main()
