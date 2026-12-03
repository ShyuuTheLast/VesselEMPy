"""Portable input roots for historical research scripts, separate from the CLI.

Environment variables override an optional local YAML. Relative paths in that
YAML resolve against its directory; defaults resolve against the working directory.
Importing this module never reads volumes or creates output directories.
"""
import os
from pathlib import Path

import yaml


def research_path(name):
    """Return the configured ``paper``, ``shared`` or ``analysis`` root."""
    if name not in {'paper', 'shared', 'analysis'}:
        raise ValueError(f'Unknown research root: {name}')
    override = os.environ.get(f'VESSELEMPY_{name.upper()}_ROOT')
    if override:
        return Path(override).expanduser().resolve()
    configured = os.environ.get('VESSELEMPY_RESEARCH_CONFIG')
    config = Path(configured or 'configs/research.local.yaml').expanduser().resolve()
    values = {}
    if configured or config.exists():
        values = yaml.safe_load(config.read_text()) or {}
        if not isinstance(values, dict) or set(values) - {'paper', 'shared', 'analysis'}:
            raise ValueError('Research config accepts only paper, shared and analysis roots')
    if name in values:
        value = values[name]
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f'Research root {name} must be a nonempty path')
        path = Path(value).expanduser()
        return (path if path.is_absolute() else config.parent / path).resolve()
    if name == 'analysis':
        return research_path('shared') / 'paper_analysis'
    return (Path('research-data') / name).resolve()
