"""Opt-in direct-distance cleanup of a saved skeleton; production defaults unchanged."""
import json
import time

import numpy as np

from .graph import branch_paths
from .thinning import junction_yardstick, path_length


def prune_studs_direct(graph, radius, factor, mask, spacing, protected=(), *, emit=None):
    """Delete terminal chains using endpoint distance and the existing width rule.

    Mutates only the supplied graph copy. Junction-to-junction paths and cycles
    are not candidates. As in the original pruner, each junction retains at
    least two arms within a round, and the width cache is rebuilt each round.
    """
    spacing = np.asarray(spacing, float)
    if spacing.shape != (3,) or not np.all(np.isfinite(spacing) & (spacing > 0)):
        raise ValueError('spacing must contain three positive finite values')
    if not np.isfinite(factor) or factor < 0:
        raise ValueError('factor must be finite and nonnegative')
    if factor == 0:
        return dict(removed_studs=0, removed_nodes=0, rounds=[], final_branches=None)
    protected = set(protected)
    slack = float(np.linalg.norm(spacing))
    removed = removed_nodes = 0
    rounds = []
    while True:
        start = time.perf_counter()
        cache, doomed = {}, []
        paths, _ = branch_paths(graph)
        tested = 0
        for path in paths:
            for stub in (path, path[::-1]):
                tip, junction = stub[0], stub[-1]
                if graph.degree(tip) != 1 or graph.degree(junction) <= 2 or tip in protected:
                    continue
                tested += 1
                size = junction_yardstick(graph, mask, spacing, radius, junction, stub[:-1], cache)
                distance = float(np.linalg.norm(graph.nodes[tip]['nm'] - graph.nodes[junction]['nm']))
                threshold = factor * size + slack
                if distance < threshold:
                    doomed.append((stub[:-1], junction, distance, threshold, size, path_length(graph, stub)))
        count = node_count = 0
        for stub, junction, distance, threshold, size, arc in sorted(doomed, key=lambda x: len(x[0])):
            if graph.degree(junction) > 2:
                if emit:
                    emit(dict(event='removed_stud', round=len(rounds) + 1,
                        tip=int(stub[0]), junction=int(junction), removed_nodes=list(map(int, stub)),
                        chord_nm=distance, arc_nm=arc, yardstick_nm=float(size), threshold_nm=float(threshold)))
                graph.remove_nodes_from(stub)
                count += 1
                node_count += len(stub)
        removed += count
        removed_nodes += node_count
        record = dict(round=len(rounds) + 1, terminal_candidates_tested=tested,
                      distance_candidates=len(doomed), removed_studs=count,
                      removed_nodes=node_count, seconds=time.perf_counter() - start)
        rounds.append(record)
        if emit:
            emit(dict(event='round_complete', **record))
        if not doomed:
            return dict(removed_studs=removed, removed_nodes=removed_nodes,
                        rounds=rounds, final_branches=len(paths))
        if not count:
            raise RuntimeError('Candidate pruning made no progress')
