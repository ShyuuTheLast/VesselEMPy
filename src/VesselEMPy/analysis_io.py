"""CSV and JSON helpers shared by the research drivers. No dataset defaults."""
import csv
from pathlib import Path

import numpy as np

from .io import digest_file as sha, write_json as _write_json


def clean(value):
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [clean(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def write_json(path, value):
    _write_json(path, clean(value))


def read_table(path):
    with Path(path).open() as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        for k, v in row.items():
            try:
                row[k] = float(v) if v else np.nan
            except ValueError:
                pass
    return rows


def col(rows, key, dtype=float):
    return np.array([r[key] for r in rows], dtype=dtype)


def table(path, rows):
    if not rows:
        raise ValueError("Empty table")
    with Path(path).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
