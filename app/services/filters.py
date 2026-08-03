"""Sample- and metadata-filtering helpers (ported from the monolith)."""
from __future__ import annotations

import pandas as pd

from app import data


def resolve_target_samples(sample_ids, country, qc_only,
                           year="ALL", region="ALL", population="ALL"):
    """Resolve the set of Sample IDs matching the given filters.

    Raises ``ValueError`` (→ surfaced as a clean error) when the filter
    combination yields no samples, instead of letting a downstream 500 happen.
    """
    df = data.df_meta.copy()

    if qc_only:
        df = df[df["QC pass"] == True]  # noqa: E712 (pandas truthiness)
    if country and country != "ALL":
        df = df[df["Country"] == country]
    if population and population != "ALL":
        df = df[df["Population"] == population]
    if region and region != "ALL":
        df = df[df["Admin level 1"] == region]

    if year and year != "ALL":
        try:
            df = df[df["Year"] == int(year)]
        except Exception:
            pass  # malformed year → ignore that filter

    if sample_ids and sample_ids.strip().upper() != "ALL":
        explicit = [s.strip() for s in sample_ids.split(",")]
        df = df[df["Sample"].isin(explicit)]

    target = df["Sample"].tolist()
    if not target:
        raise ValueError(
            "No samples found matching those filters "
            "(e.g. no data for that specific Year/Region)."
        )
    return target


def _multi_filter_values(val):
    """Parse a possibly comma-separated filter value into a list (None == ALL)."""
    if not val:
        return None
    parts = [v.strip() for v in str(val).split(",")
             if v.strip() and v.strip().upper() != "ALL"]
    return parts or None


def filter_metadata_df(country="ALL", population="ALL", year="ALL", qc_only=True):
    """Filter the cached metadata by (multi-valued) country / population / year + QC."""
    df = data.df_meta
    if qc_only and "QC pass" in df.columns:
        df = df[df["QC pass"] == True]  # noqa: E712
    countries = _multi_filter_values(country)
    if countries and "Country" in df.columns:
        df = df[df["Country"].isin(countries)]
    populations = _multi_filter_values(population)
    if populations and "Population" in df.columns:
        df = df[df["Population"].isin(populations)]
    years = _multi_filter_values(year)
    if years and "Year" in df.columns:
        wanted = set()
        for y in years:
            try:
                wanted.add(int(float(y)))
            except Exception:
                pass
        if wanted:
            yr = pd.to_numeric(df["Year"], errors="coerce")
            df = df[yr.isin(wanted)]
    return df
