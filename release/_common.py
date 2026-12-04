"""Shared helpers for the release builders: read a species data config."""
from __future__ import annotations

import json
from pathlib import Path


def load_config(path: str | Path) -> dict:
    """Load a malariagen_data-style data config (see configs/*.json)."""
    with open(path) as fh:
        return json.load(fh)


def release_path(release: str | Path, cfg: dict, key: str) -> Path:
    """Resolve a config path (e.g. ``reference_path``) inside the release dir."""
    return Path(release) / cfg[key].rstrip("/")
