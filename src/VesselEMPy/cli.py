"""Headless command line interface."""
import argparse
import json
import subprocess
from .config import load_config
from .pipeline import run


def main(argv=None):
    parser = argparse.ArgumentParser(prog="VesselEMPy", description='VesselEMPy configuration-driven pipeline')
    parser.add_argument('command', choices=['run', 'skeleton', 'graph', 'segment', 'report', 'status', 'view', 'estimate', 'calibrate', 'project-classes', 'prune-studs'])
    parser.add_argument('--config', default='config.yaml', help='Dataset YAML or main switchboard YAML')
    parser.add_argument('--force', action='store_true', help='Recompute requested stage and all prerequisites')
    parser.add_argument('--reference', help='Accepted run directory, required for calibrate')
    parser.add_argument('--calibration', help='Calibration JSON: output for calibrate, input for estimate')
    parser.add_argument('--method', choices=['volume','cross-section'], help='Estimator method (default: volume)')
    parser.add_argument('--fill-holes', action='store_true', help='Explicitly fill enclosed holes for volume estimation and its candidate')
    parser.add_argument('--closing-radius-nm', type=float, default=0, help='Explicit physical-ball closing radius before optional filling (default: 0)')
    parser.add_argument('--slurm', action='store_true', help='Write a Slurm script for this command instead of running it')
    parser.add_argument('--submit', action='store_true', help='Write the Slurm script and submit it with sbatch')
    parser.add_argument('--source-run', help='Saved source run for project-classes or prune-studs')
    parser.add_argument('--class-table', help='CSV covering every branch_id with a positive class_id')
    parser.add_argument('--class-column', default='class_id', help='Class-table value column (project-classes)')
    parser.add_argument('--attribute-name', default='vessel_class', help='New categorical node attribute (project-classes)')
    parser.add_argument('--destination', help='New output directory for project-classes or prune-studs')
    parser.add_argument('--offset-xyz-nm', nargs=3, type=float, default=[0, 0, 0],
                        help='Physical XYZ offset in nm for prune-studs skeleton displays')
    parser.add_argument('--expected-graph-sha256', help='Graph hash associated with the class table')
    parser.add_argument('--legend', help='Optional class legend JSON with classes: [{id, name, color}]')
    parser.add_argument('--precomputed', action='store_true', help='Also write a local Neuroglancer precomputed volume and class skeletons')
    parser.add_argument('--projection-workers', type=int, default=1, help='CPU processes for class projection/compression; default 1 (project-classes only)')
    parser.add_argument('--voxel-offset-xyz', nargs=3,type=int,default=[0,0,0],help='Precomputed global offset in XYZ voxels; defaults to crop-local coordinates')
    args = parser.parse_args(argv)
    if (args.slurm or args.submit) and args.command in ('status', 'view', 'project-classes', 'prune-studs'):
        parser.error('--slurm/--submit are not supported for this command; run saved-run tools within an allocation')
    saved_run_commands = ('project-classes', 'prune-studs')
    if args.command in saved_run_commands:
        if not args.source_run or not args.destination:
            parser.error(f'{args.command} requires --source-run and --destination')
        if args.force:
            parser.error(f'{args.command} preserves outputs; choose a new destination instead of --force')
    elif args.source_run or args.destination:
        parser.error('--source-run/--destination require project-classes or prune-studs')
    if args.command=='project-classes':
        if not args.class_table:
            parser.error('project-classes requires --class-table')
    elif any([args.class_table,args.precomputed,args.legend,args.expected_graph_sha256,
              args.projection_workers != 1, args.class_column != 'class_id',
              args.attribute_name != 'vessel_class', args.voxel_offset_xyz != [0, 0, 0]]):
        parser.error('Class projection/export options require project-classes')
    if args.offset_xyz_nm != [0, 0, 0] and args.command != 'prune-studs':
        parser.error('--offset-xyz-nm requires prune-studs')
    if (args.method or args.fill_holes or args.closing_radius_nm) and args.command != 'estimate':
        parser.error('--method/--fill-holes are only supported for estimate')
    if args.calibration and (args.method or args.fill_holes or args.closing_radius_nm):
        parser.error('Reference calibration cannot be combined with binary-volume estimator options')
    if (args.fill_holes or args.closing_radius_nm) and args.method == 'cross-section':
        parser.error('--fill-holes requires the volume method')
    if args.command == 'calibrate' and (not args.reference or not args.calibration):
        parser.error('calibrate requires --reference and --calibration')
    if args.reference and args.command != 'calibrate':
        parser.error('--reference is only supported for calibrate')
    if args.calibration and args.command not in ('calibrate','estimate'):
        parser.error('--calibration is only supported for calibrate or estimate')
    try:
        if args.command == 'prune-studs':
            from .saved_cleanup import prune_saved_studs
            result = prune_saved_studs(args.source_run, args.destination,
                                       offset_xyz_nm=args.offset_xyz_nm)
            print(json.dumps(result, indent=2))
            return 0
        if args.command=='project-classes':
            from .attributes import project_classes
            result=project_classes(args.source_run,args.class_table,args.destination,
                attribute=args.attribute_name,column=args.class_column,precomputed=args.precomputed,
                voxel_offset_xyz=args.voxel_offset_xyz,expected_graph_sha256=args.expected_graph_sha256,legend=args.legend,
                workers=args.projection_workers)
            print(json.dumps(result,indent=2))
            return 0
        if args.slurm or args.submit:
            from pathlib import Path
            from .hpc import write_job, submit
            forwarded = ['--config', str(Path(args.config).resolve())]
            forwarded += ['--force'] * args.force + ['--fill-holes'] * args.fill_holes
            for flag, value in [('--reference', args.reference), ('--calibration', args.calibration)]:
                if value:
                    forwarded += [flag, str(Path(value).resolve())]
            if args.method:
                forwarded += ['--method', args.method]
            if args.closing_radius_nm:
                forwarded += ['--closing-radius-nm', repr(args.closing_radius_nm)]
            script = write_job(load_config(args.config), args.command, forwarded)
            print(submit(script) if args.submit else f'Wrote {script}\nSubmit with: sbatch {script}')
            return 0
        if args.command == 'calibrate':
            from .calibration import calibrate
            print(json.dumps(calibrate(load_config(args.config),args.reference,args.calibration),indent=2))
            return 0
        if args.command == 'estimate':
            if args.calibration:
                from .calibration import estimate_calibrated
                print(json.dumps(estimate_calibrated(load_config(args.config),args.calibration),indent=2))
                return 0
            if args.method == 'cross-section':
                from .estimation import estimate
                result=estimate(load_config(args.config))
            else:
                from .volume_estimation import estimate_volume
                result=estimate_volume(load_config(args.config),fill_holes=args.fill_holes,closing_radius_nm=args.closing_radius_nm)
            print(json.dumps(result, indent=2))
            return 0
        if args.command == 'view':
            from .viewer import serve
            serve(load_config(args.config))
            return 0
        result = run(load_config(args.config), target='report' if args.command in ('run', 'status') else args.command,
                     force=args.force, status=args.command == 'status')
    except (ValueError, OSError, KeyError, MemoryError, ImportError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f'Error: {exc}\n')
    print(json.dumps(result, indent=2))
    return 0
