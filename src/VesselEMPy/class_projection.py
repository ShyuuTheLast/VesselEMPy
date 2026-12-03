"""Bounded parallel projection of saved branch ownership into categorical volumes.

Workers own read-only HDF5 handles and disjoint precomputed chunks. They return
gzip-compressed HDF5 chunks to ONE parent writer; no HDF5 file has concurrent
writers. Multiple class tables share each source read and foreground count.
"""
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import ExitStack
import itertools
import json
import multiprocessing
import os
from pathlib import Path
import time
import zlib

import h5py
import numpy as np
import yaml

from .io import digest_file, load_arrays, save_arrays, write_json

_STATE = None


def _initialize(source_path, mask_path, mask_key, labels, variants, h5_chunk, offset, origin):
    global _STATE
    _close_worker()
    source = h5py.File(source_path, 'r', rdcc_nbytes=64 * 1024**2)
    mask = h5py.File(mask_path, 'r', rdcc_nbytes=32 * 1024**2)
    volumes = []
    for variant in variants:
        if variant['precomputed']:
            from cloudvolume import CloudVolume
            volumes.append(CloudVolume('file://' + variant['precomputed'], parallel=1,
                cache=False, compress=False, progress=False, fill_missing=False,
                non_aligned_writes=False))
        else:
            volumes.append(None)
    _STATE = dict(source=source, mask=mask, mask_key=mask_key, labels=labels,
        variants=variants, h5_chunk=h5_chunk, offset=np.asarray(offset),
        origin=np.asarray(origin), volumes=volumes)


def _close_worker():
    global _STATE
    if _STATE is not None:
        _STATE['source'].close()
        _STATE['mask'].close()
        _STATE = None


def _tiles(shape, step):
    for start in itertools.product(*(range(0, n, c) for n, c in zip(shape, step))):
        yield start, tuple(min(n, a + c) for n, a, c in zip(shape, start, step))


def _project_tile(bounds):
    state = _STATE
    started = time.perf_counter()
    cpu = time.process_time()
    start, stop = (np.asarray(v) for v in bounds)
    selection = tuple(slice(int(a), int(b)) for a, b in
        zip(start + state['origin'], stop + state['origin']))
    block = state['source']['main'][selection]
    mask_values = state['mask'][state['mask_key']][selection]
    timing = {'read': time.perf_counter() - started}
    tick = time.perf_counter()
    n = len(state['variants'][0]['lut'])
    if block.dtype.kind not in 'iu' or np.any(block < 0) or block.max() >= n:
        raise ValueError('Branch volume contains unknown IDs')
    foreground = block != 0
    labels = state['labels']
    mask = mask_values == labels[0] if len(labels) == 1 else np.isin(mask_values, labels)
    if not np.array_equal(mask, foreground):
        raise ValueError('Branch volume does not exactly cover the selected input mask')
    hist = np.bincount(block[foreground].astype(np.intp), minlength=n)
    ids = np.flatnonzero(hist)
    counts = hist[ids]
    del mask_values, mask, foreground, hist
    timing['validate_count'] = time.perf_counter() - tick
    chunks_by_variant = []
    timing.update(lookup=0., hdf5_compress=0., precomputed=0.)
    for variant, cv in zip(state['variants'], state['volumes']):
        tick = time.perf_counter()
        if np.any(variant['lut'][ids] == 0):
            raise ValueError('Unmapped foreground branch ID')
        values = variant['lut'][block]
        timing['lookup'] += time.perf_counter() - tick
        tick = time.perf_counter()
        encoded = []
        for a, b in _tiles(values.shape, state['h5_chunk']):
            part = values[tuple(slice(x, y) for x, y in zip(a, b))]
            if part.shape != tuple(state['h5_chunk']):
                padded = np.zeros(state['h5_chunk'], dtype='<u4')
                padded[tuple(slice(0, s) for s in part.shape)] = part
                part = padded
            data = zlib.compress(np.asarray(part, dtype='<u4').tobytes(order='C'), 1)
            encoded.append((tuple(int(x) for x in start + a), data))
        chunks_by_variant.append(encoded)
        timing['hdf5_compress'] += time.perf_counter() - tick
        if cv is not None:
            tick = time.perf_counter()
            lo, hi = state['offset'] + start[::-1], state['offset'] + stop[::-1]
            cv[tuple(slice(int(a), int(b)) for a, b in zip(lo, hi))] = \
                np.asfortranarray(values.transpose(2, 1, 0))
            timing['precomputed'] += time.perf_counter() - tick
    return dict(chunks=chunks_by_variant, ids=ids, counts=counts, timing=timing,
        worker_cpu_seconds=time.process_time() - cpu,
        worker_wall_seconds=time.perf_counter() - started, pid=os.getpid())


def project_volume_chunks(source_path, mask_path, mask_key, labels, variants, *,
                          shape, spacing, offset, workers=1, chunk_xyz=(256, 256, 32),
                          origin_zyx=(0, 0, 0), progress=True):
    """Internal export engine; caller verifies provenance and creates directories.

    ``origin_zyx`` is for representative-crop benchmarks only. Each variant has
    a lookup table, names, attribute, output directory, and precomputed flag.
    """
    if not isinstance(workers, int) or isinstance(workers, bool) or workers < 1:
        raise ValueError('workers must be a positive integer')
    shape = tuple(map(int, shape))
    chunk_xyz = tuple(map(int, chunk_xyz))
    h5_chunk = tuple(min(a, b) for a, b in zip(shape, (8, 128, 128)))
    # Every task owns whole HDF5 and Neuroglancer chunks, including padded edges.
    task_shape = tuple(map(int, np.lcm(h5_chunk, chunk_xyz[::-1]) * [1, 2, 2]))
    task_count = int(np.prod([(n + c - 1) // c for n, c in zip(shape, task_shape)]))
    started = time.perf_counter()
    timing = {}; worker_cpu = 0.; parent_write = 0.; pids = set()
    branch_counts = np.zeros(len(variants[0]['lut']), dtype=np.int64)
    source_variants = []
    with ExitStack() as stack:
        datasets = []
        for variant in variants:
            out = Path(variant['out'])
            target = stack.enter_context(h5py.File(out / 'segmentation.tmp.h5', 'w'))
            result = target.create_dataset('main', shape=shape, dtype='<u4',
                chunks=h5_chunk, compression='gzip', compression_opts=1)
            result.attrs.update(dict(attribute=variant['attribute'], axes='ZYX',
                voxel_size_nm=spacing, voxel_offset_xyz=offset,
                method='lookup_on_saved_branch_volume',
                source_graph_sha256=variant.get('graph_hash', 'benchmark')))
            datasets.append(result)
            pre = None
            if variant['precomputed']:
                from cloudvolume import CloudVolume
                pre = out / 'precomputed.partial'
                info = CloudVolume.create_new_info(num_channels=1, layer_type='segmentation',
                    data_type='uint32', encoding='compressed_segmentation',
                    resolution=list(spacing[::-1]), voxel_offset=list(offset),
                    volume_size=list(shape[::-1]), chunk_size=list(chunk_xyz),
                    compressed_segmentation_block_size=[8, 8, 8])
                info['segment_properties'] = 'segment_properties'
                cv = CloudVolume('file://' + str(pre), info=info, compress=False,
                    progress=False, parallel=1, cache=False)
                cv.commit_info()
                props = pre / 'segment_properties'; props.mkdir()
                names = variant['names']
                write_json(props / 'info', {'@type': 'neuroglancer_segment_properties',
                    'inline': {'ids': [str(k) for k in sorted(names)], 'properties': [
                        {'id': 'label', 'type': 'label', 'values': [names[k] for k in sorted(names)]}]}})
            source_variants.append(dict(lut=variant['lut'], precomputed=str(pre) if pre else None))
        initargs = (str(source_path), str(mask_path), mask_key, list(labels), source_variants,
            h5_chunk, list(offset), list(origin_zyx))
        jobs = iter(_tiles(shape, task_shape))
        last_print = started
        completed = 0

        def consume(record):
            nonlocal worker_cpu, parent_write, last_print, completed
            tick = time.perf_counter()
            for result, chunks in zip(datasets, record['chunks']):
                for position, compressed in chunks:
                    result.id.write_direct_chunk(position, compressed, filter_mask=0)
            parent_write += time.perf_counter() - tick
            branch_counts[record['ids']] += record['counts']
            for key, value in record['timing'].items():
                timing[key] = timing.get(key, 0.) + value
            worker_cpu += record['worker_cpu_seconds']; pids.add(record['pid'])
            completed += 1
            if progress and (time.perf_counter() - last_print >= 10 or completed == task_count):
                print(json.dumps(dict(stage='parallel_class_projection', tiles=completed,
                    tiles_total=task_count, workers=workers,
                    seconds=time.perf_counter() - started)), flush=True)
                last_print = time.perf_counter()

        if workers == 1:
            _initialize(*initargs)
            try:
                for job in jobs:
                    consume(_project_tile(job))
            finally:
                _close_worker()
        else:
            # Spawn: never fork an open HDF5 handle or a threaded library.
            with ProcessPoolExecutor(max_workers=workers,
                    mp_context=multiprocessing.get_context('spawn'),
                    initializer=_initialize, initargs=initargs) as pool:
                pending = set()
                for job in itertools.islice(jobs, workers * 2):
                    pending.add(pool.submit(_project_tile, job))
                while pending:
                    done, pending = wait(pending, return_when=FIRST_COMPLETED)
                    for future in done:
                        consume(future.result())
                        job = next(jobs, None)
                        if job is not None:
                            pending.add(pool.submit(_project_tile, job))
        assert completed == task_count
    counts_by_variant = []
    for variant in variants:
        counts_by_variant.append({str(label): int(branch_counts[variant['lut'] == label].sum())
            for label in variant['names']})
    return dict(seconds=time.perf_counter() - started, workers=workers,
        task_shape_zyx=list(task_shape), hdf5_chunk_zyx=list(h5_chunk), tiles=completed,
        worker_pids=sorted(pids), summed_worker_phase_seconds=timing,
        worker_cpu_seconds=worker_cpu, parent_hdf5_write_seconds=parent_write,
        selected_voxels=int(branch_counts.sum()), counts_by_variant=counts_by_variant,
        branch_counts=branch_counts)


def project_class_variants(source_run, variants, *, workers=4, precomputed=True,
                           voxel_offset_xyz=(0, 0, 0), expected_graph_sha256=None,
                           chunk_xyz=(256, 256, 32)):
    """Project named class-table variants together using one verified source read.

    variants maps a name to {class_table, destination, attribute, [column, legend]}.
    All destinations must be new. Existing graph/ownership artifacts are read-only.
    """
    from .attributes import attach_attribute, class_lookup, export_skeletons
    started = time.perf_counter()
    root = Path(source_run).resolve()
    if not variants:
        raise ValueError('At least one class variant is required')
    if not isinstance(workers, int) or isinstance(workers, bool) or workers < 1:
        raise ValueError('workers must be a positive integer')
    offset = np.asarray(voxel_offset_xyz); chunk = np.asarray(chunk_xyz)
    if offset.shape != (3,) or offset.dtype.kind not in 'iu':
        raise ValueError('voxel_offset_xyz must contain three integer XYZ offsets')
    if chunk.shape != (3,) or chunk.dtype.kind not in 'iu' or np.any(chunk <= 0):
        raise ValueError('Invalid XYZ chunk dimensions')
    cfg = yaml.safe_load((root / 'resolved-config.yaml').read_text())
    hashes = {n: digest_file(root / n) for n in ['graph.npz', 'branches.json', 'segmentation.h5']}
    graph_hash = hashes['graph.npz']
    if expected_graph_sha256 and graph_hash != expected_graph_sha256:
        raise ValueError('Class table was calculated from a different graph')
    for stage, files in [('graph', ['graph.npz', 'branches.json']), ('segment', ['segmentation.h5'])]:
        marker = json.loads((root / (stage + '.stage.json')).read_text())
        if marker.get('status') != 'complete':
            raise ValueError(f'Source {stage} stage is incomplete')
        for name in files:
            if marker.get('artifacts', {}).get(name) != hashes[name]:
                raise ValueError(f'Source artifact hash mismatch: {name}')
    graph = load_arrays(root / 'graph.npz')
    branches = json.loads((root / 'branches.json').read_text())
    spacing = cfg['input']['voxel_size_nm']
    prepared = []; destinations = []
    for name, spec in variants.items():
        out = Path(spec['destination']).resolve(); table = Path(spec['class_table']).resolve()
        if out == root or (out.exists() and any(out.iterdir())) or out in destinations:
            raise ValueError('Use distinct new empty output directories; saved runs are immutable inputs')
        destinations.append(out)
        lut, names = class_lookup(table, [b['id'] for b in branches], spec.get('column', 'class_id'))
        attribute = spec.get('attribute', 'vessel_class')
        attributed = attach_attribute(graph, lut, attribute)
        legend = json.loads(Path(spec['legend']).read_text()) if spec.get('legend') else {
            'classes': [dict(id=k, name=v) for k, v in names.items()]}
        if {int(c['id']) for c in legend['classes']} != set(names):
            raise ValueError('Legend IDs do not match class table')
        prepared.append(dict(name=name, out=out, table=table, lut=lut, names=names,
            attribute=attribute, attributed=attributed, legend=legend,
            precomputed=precomputed, graph_hash=graph_hash))
    with h5py.File(root / 'segmentation.h5', 'r') as source, h5py.File(cfg['input']['path'], 'r') as mask:
        ds = source['main']
        if ds.dtype.kind not in 'iu' or ds.attrs.get('attribute') != 'branch' or ds.attrs.get('axes') != 'ZYX':
            raise ValueError('Source must be a branch-ID volume with ZYX axes')
        if ds.shape != mask[cfg['input']['dataset']].shape or not np.array_equal(ds.attrs.get('voxel_size_nm'), spacing):
            raise ValueError('Input mask and branch volume shape/spacing mismatch')
        shape = ds.shape
    for variant in prepared:
        out = variant['out']; out.mkdir(parents=True, exist_ok=True)
        write_json(out / 'projection.status.json', dict(status='running', source_run=str(root)))
        save_arrays(out / 'graph.npz', **variant.pop('attributed'))
        write_json(out / 'class_legend.json', variant['legend'])
        (out / 'branch_classes.csv').write_bytes(variant['table'].read_bytes())
    try:
        stats = project_volume_chunks(root / 'segmentation.h5', cfg['input']['path'],
            cfg['input']['dataset'], cfg['input']['labels'], prepared, shape=shape,
            spacing=spacing, offset=offset.tolist(), workers=workers, chunk_xyz=chunk.tolist())
        branch_counts = stats.pop('branch_counts')
        reports = {}
        for variant, counts in zip(prepared, stats['counts_by_variant']):
            out = variant['out']; skeletons = None; readback = []
            if precomputed:
                from cloudvolume import CloudVolume
                pre = out / 'precomputed.partial'
                cv = CloudVolume('file://' + str(pre), fill_missing=False, progress=False)
                with h5py.File(out / 'segmentation.tmp.h5', 'r') as f:
                    ds = f['main']
                    for z in range(0, shape[0], int(chunk[2])):
                        sample = ds[z:min(z + 4, shape[0]), ::8, ::8]
                        occupied = np.argwhere(sample > 0)
                        starts = [[z, 0, 0], [min(z + int(chunk[2]), shape[0]) - 1,
                            max(shape[1] - 16, 0), max(shape[2] - 16, 0)]]
                        if len(occupied):
                            p = occupied[len(occupied) // 2] * [1, 8, 8] + [z, 0, 0]
                            starts.append(p.tolist())
                        for a in starts:
                            b = np.minimum(np.array(a) + [4, 16, 16], shape)
                            sel = tuple(slice(int(x), int(y)) for x, y in zip(a, b))
                            lo, hi = offset + np.asarray(a)[::-1], offset + b[::-1]
                            got = np.asarray(cv[tuple(slice(int(x), int(y)) for x, y in zip(lo, hi))])[..., 0].transpose(2, 1, 0)
                            if not np.array_equal(got, ds[sel]):
                                raise ValueError('Precomputed read-back differs from projected labels')
                            readback.append(dict(local_zyx=a, shape=(b - a).tolist()))
                skeletons = export_skeletons(pre / 'skeletons', graph, branches, variant['lut'],
                    offset * np.asarray(spacing)[::-1], variant['attribute'])
                cv.info['skeletons'] = 'skeletons'; cv.commit_info()
            os.replace(out / 'segmentation.tmp.h5', out / 'segmentation.h5')
            if precomputed:
                os.replace(out / 'precomputed.partial', out / 'precomputed')
            report = dict(source_run=str(root), source_graph_sha256=graph_hash,
                source_branch_volume_sha256=hashes['segmentation.h5'],
                implementation_sha256=digest_file(Path(__file__)),
                class_table_sha256=digest_file(variant['table']),
                expected_graph_sha256=expected_graph_sha256, attribute=variant['attribute'],
                method='branch_class_lut[existing_branch_volume]', selected_voxels=stats['selected_voxels'],
                assigned_nonzero_voxels=sum(counts.values()), nonzero_outside_selection=0,
                unassigned_selected_voxels=0, voxel_counts=counts, shape_zyx=list(shape),
                spacing_zyx_nm=list(spacing), voxel_offset_xyz=offset.tolist(),
                sparse_unowned_junction_nodes=int(np.count_nonzero(graph['branch'] == 0)),
                junction_policy='Shared unowned junctions retain sparse zero; dense labels reuse saved branch ownership.',
                preserved_projection='Exact class lookup on verified saved branch ownership; no new seeds or geometry changes.',
                precomputed=precomputed, precomputed_encoding='compressed_segmentation' if precomputed else None,
                precomputed_readback_cutouts=readback, skeletons=skeletons,
                execution=stats, shared_variants=[v['name'] for v in prepared],
                seconds=time.perf_counter() - started,
                output_sha256={n: digest_file(out / n) for n in ['graph.npz', 'segmentation.h5', 'branch_classes.csv']})
            write_json(out / 'projection.json', report)
            reports[variant['name']] = report
        # Publish completion only after every variant has finished validation.
        for variant in prepared:
            write_json(variant['out'] / 'projection.status.json', dict(status='complete', seconds=time.perf_counter() - started))
        return dict(variants=reports, execution=stats,
            branch_voxel_counts={str(i): int(n) for i, n in enumerate(branch_counts) if n},
            seconds=time.perf_counter() - started)
    except BaseException as error:
        for variant in prepared:
            write_json(variant['out'] / 'projection.status.json', dict(status='failed', error=str(error)))
        raise
