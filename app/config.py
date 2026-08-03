"""Runtime configuration for the Pf8 Proxy fork.

All settings are read from environment variables (optionally from a ``.env`` file
in the project root) so the app can be re-deployed elsewhere without touching the
code. A tiny built-in ``.env`` loader is used to avoid an extra dependency.

Environment variables (all optional, sensible defaults):
  PF8_HOST        interface to bind                      (default 0.0.0.0)
  PF8_PORT        port to bind                           (default 9000)
  PF8_CACHE_DIR   path to the heavy artefact cache       (default <root>/cache)
  PF8_VERSION     version string shown in the UI / docs  (default 9.0.0-fork)
  PF8_DATA_MODE   default data source per request when the caller does not pass
                  an explicit ?source= : "local" or "cloud"  (default: local)
  PF8_LOCAL_URL   path to a LOCAL Pf8 release dir, used for source=local.
                  Must contain metadata/ reference/ annotations/ zarr/  (the
                  layout malariagen_data.Pf8 expects). Build it with
                  scripts/build_local_zarr.sh. (default: ~/Pf8/local-release)
  PF8_CLOUD_URL   override the CLOUD Pf8 location, used for source=cloud.
                  Empty = malariagen_data's default public Sanger S3 bucket.
  PF8_DATA_URL    deprecated alias for PF8_LOCAL_URL (back-compat).

Note: the bundled ``analysis`` and ``browser`` packages resolve the cache
directory relative to their own location (``<root>/cache``); the repo ships a
``cache`` symlink pointing at the shared artefacts, so PF8_CACHE_DIR is mainly
informational unless you also repoint that symlink.
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

# pf8-proxy/  (parent of the app/ package)
BASE_DIR = Path(__file__).resolve().parent.parent


def _load_dotenv(path: Path) -> None:
    """Minimal KEY=VALUE .env loader (no external dependency).

    Existing environment variables win, so container/orchestrator settings are
    never overridden by a checked-in .env file.
    """
    if not path.exists():
        return
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        os.environ.setdefault(key.strip(), value.strip().strip('"').strip("'"))


_load_dotenv(BASE_DIR / ".env")


_DEFAULT_LOCAL_URL = os.path.expanduser("~/MalariGEM/Pf8/local-release")


@dataclass(frozen=True)
class Settings:
    host: str = os.environ.get("PF8_HOST", "0.0.0.0")
    port: int = int(os.environ.get("PF8_PORT", "9000"))
    cache_dir: Path = Path(os.environ.get("PF8_CACHE_DIR", str(BASE_DIR / "cache")))
    # Default per-request data source ("local" or "cloud") when none is given.
    data_mode: str = (os.environ.get("PF8_DATA_MODE", "local").strip().lower() or "local")
    # Local offline release dir for source=local. PF8_DATA_URL kept as alias.
    local_url: str = (
        os.environ.get("PF8_LOCAL_URL")
        or os.environ.get("PF8_DATA_URL")
        or _DEFAULT_LOCAL_URL
    )
    # None → malariagen_data uses its default public Sanger S3 bucket.
    cloud_url: str | None = os.environ.get("PF8_CLOUD_URL") or None
    version: str = os.environ.get("PF8_VERSION", "9.0.0-fork")
    title: str = "Pf8 Genomic Data Proxy"

    base_dir: Path = BASE_DIR
    templates_dir: Path = BASE_DIR / "templates"
    static_dir: Path = BASE_DIR / "static"


settings = Settings()
