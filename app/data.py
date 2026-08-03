"""Data-access layer: the single source of truth for data clients and globals.

This module builds the MalariaGEN Pf8 client(s) and all derived, cached values
once at import time. Every router and service obtains the client it needs from
here via :func:`get_pf8`, so the heavy load happens exactly once and there is no
duplicated data-access logic.

Two interchangeable clients are built:
  - ``pf8_cloud``  malariagen_data.Pf8 over the public Sanger S3 bucket
  - ``pf8_local``  malariagen_data.Pf8 over a local offline release dir
                   (``settings.local_url``), or ``None`` if that dir is absent

Which one a request uses is decided per-request by :func:`get_pf8`, driven by a
``source`` value ("local" / "cloud"). The default when a request does not pass
one is ``settings.data_mode`` (``local`` out of the box). A request sets its
source via the :func:`source_dependency` FastAPI dependency (wired in main.py),
which stores it in a :class:`contextvars.ContextVar` so the choice is visible to
every service/workflow without threading a parameter through every call.

The small derived caches below (metadata, gene dictionary, summary aggregates,
contigs) are identical across both sources, so they are loaded once from a single
"primary" client (cloud by default — always reachable).

Loaded on import:
  - ``pf8``            primary client (back-compat alias; == the cache source)
  - ``df_meta``        cached sample metadata table
  - ``df_features``    cached genome features (gene/mRNA/CDS annotations)
  - ``GENE_NAME_MAP``  common-name -> PlasmoDB ID lookup
  - summary aggregates used by the metadata endpoints + the dashboard
"""
from __future__ import annotations

import contextvars
import os

import malariagen_data
import numpy as np  # noqa: F401  (kept for parity / downstream convenience)
import pandas as pd
from fastapi import Query

from app.config import settings

VALID_SOURCES = ("local", "cloud")


def _make_cloud():
    if settings.cloud_url:
        print(f"▶ [data] Cloud client → {settings.cloud_url}")
        return malariagen_data.Pf8(url=settings.cloud_url)
    print("▶ [data] Cloud client → MalariaGEN public Sanger S3")
    return malariagen_data.Pf8()


def _make_local():
    """Build the local-release client, or None if the release dir is absent.

    Only requires the directory to exist (instantiation does no I/O); the heavy
    ``zarr/`` may still be unpacking — variant_calls() simply fails until ready,
    while metadata/reference/annotations already work."""
    url = settings.local_url
    if url and os.path.isdir(url):
        print(f"▶ [data] Local client → {url}")
        return malariagen_data.Pf8(url=url)
    print(f"▶ [data] Local Pf8 release not found at {url!r} — source=local disabled")
    return None


pf8_cloud = _make_cloud()
pf8_local = _make_local()

# Default request source: honour the setting, but fall back to cloud if local
# isn't configured so the app is always functional.
_default_source = settings.data_mode if settings.data_mode in VALID_SOURCES else "local"
if _default_source == "local" and pf8_local is None:
    print("▶ [data] data_mode=local but no local release — defaulting requests to cloud")
    _default_source = "cloud"

_current_source: contextvars.ContextVar[str] = contextvars.ContextVar(
    "pf8_source", default=_default_source
)


def normalize_source(source: str | None) -> str | None:
    """Return a valid source ('local'/'cloud') or None if unrecognised/empty."""
    s = (source or "").strip().lower()
    return s if s in VALID_SOURCES else None


def set_source(source: str | None) -> str:
    """Set the active source for the current context; returns the effective one."""
    ns = normalize_source(source)
    if ns is not None:
        _current_source.set(ns)
    return _current_source.get()


def current_source() -> str:
    return _current_source.get()


def get_pf8(source: str | None = None):
    """Return the Pf8 client for ``source`` (or the current/default source).

    Falls back to the cloud client if the requested local client is unavailable.
    """
    src = normalize_source(source) or _current_source.get()
    if src == "local":
        if pf8_local is None:
            return pf8_cloud
        return pf8_local
    return pf8_cloud


async def source_dependency(
    source: str | None = Query(
        None, description="Data source for this query: 'local' (server copy) or "
                          "'cloud' (Sanger S3). Defaults to the server's data_mode."
    ),
) -> str:
    """FastAPI dependency: bind the request's data source into the context.

    Declared ``async`` on purpose — it runs in the request's own task, so the
    ContextVar it sets is copied into the threadpool that runs the (sync)
    endpoint, making the choice visible to every downstream service/workflow."""
    return set_source(source)


# Primary client for the source-independent caches below (always reachable).
pf8 = pf8_cloud

print("▶ [data] Caching sample metadata…")
df_meta = pf8.sample_metadata()
AVAILABLE_COUNTRIES = sorted(df_meta["Country"].dropna().unique().tolist())
AVAILABLE_YEARS = (
    sorted(df_meta["Year"].dropna().unique().astype(int).tolist())
    if "Year" in df_meta.columns else []
)
AVAILABLE_REGIONS = (
    sorted(df_meta["Admin level 1"].dropna().unique().tolist())
    if "Admin level 1" in df_meta.columns else []
)
AVAILABLE_POPULATIONS = (
    sorted(df_meta["Population"].dropna().unique().tolist())
    if "Population" in df_meta.columns else []
)
META_COLUMNS = df_meta.columns.tolist()
TOTAL_SAMPLES = len(df_meta)

print("▶ [data] Building gene dictionary…")
df_features = pf8.genome_features(attributes=["Name", "ID", "Parent"])
GENE_NAME_MAP: dict[str, str] = {}
for _, row in df_features.dropna(subset=["Name"]).iterrows():
    if isinstance(row["Name"], str) and isinstance(row["ID"], str):
        GENE_NAME_MAP[row["Name"].upper()] = row["ID"]

# ── Pre-computed summary statistics (served by /metadata/* and the dashboard) ──
COUNTRY_COUNTS = (
    df_meta.groupby("Country").size().reset_index(name="count")
    .sort_values("count", ascending=False)
    .to_dict(orient="records")
)
STUDY_COUNTS = (
    df_meta.groupby("Study").size().reset_index(name="count")
    .sort_values("count", ascending=False)
    .to_dict(orient="records")
)
POPULATION_COUNTS = (
    df_meta.groupby("Population").size().reset_index(name="count")
    .sort_values("count", ascending=False)
    .to_dict(orient="records")
) if "Population" in df_meta.columns else []
QC_PASS_COUNT = int(df_meta["QC pass"].sum()) if "QC pass" in df_meta.columns else 0
QC_FAIL_COUNT = TOTAL_SAMPLES - QC_PASS_COUNT

# Samples per collection year (for the Metadata dashboard).
try:
    _years = pd.to_numeric(df_meta["Year"], errors="coerce").dropna().astype(int)
    YEAR_COUNTS = (
        _years.value_counts().sort_index()
        .rename_axis("year").reset_index(name="count").to_dict(orient="records")
    )
except Exception:
    YEAR_COUNTS = []

# Pf7 -> Pf8 overlap (how many samples are new in Pf8).
if "Sample was in Pf7" in df_meta.columns:
    _in_pf7 = int(df_meta["Sample was in Pf7"].sum())
    PF7_OVERLAP = {"in_pf7": _in_pf7, "new_in_pf8": TOTAL_SAMPLES - _in_pf7}
else:
    PF7_OVERLAP = {}

CONTIGS = list(pf8.contigs) if hasattr(pf8, "contigs") else []

print(
    f"✓ [data] Ready — {TOTAL_SAMPLES:,} samples, {len(GENE_NAME_MAP):,} named genes, "
    f"{len(AVAILABLE_POPULATIONS)} populations, {len(CONTIGS)} contigs"
)
