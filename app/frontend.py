"""Builds the Jinja2 context for index.html.

The template was extracted from the monolith's rendered HTML; the few
data-derived blocks (dropdown option lists + the total-samples stat) are injected
here so the UI stays dynamic with the live dataset instead of being baked in.
"""
from __future__ import annotations

from app import data
from app.config import settings


def index_context() -> dict:
    country_options = "".join(
        f'<option value="{c["Country"]}">{c["Country"]} ({c["count"]:,})</option>'
        for c in data.COUNTRY_COUNTS
    )
    year_options = "".join(
        f'<option value="{y}">{y}</option>' for y in data.AVAILABLE_YEARS
    )
    region_options = "".join(
        f'<option value="{r}">{r}</option>' for r in data.AVAILABLE_REGIONS
    )
    population_options = "".join(
        f'<option value="{p["Population"]}">{p["Population"]} ({p["count"]:,})</option>'
        for p in data.POPULATION_COUNTS
    )
    return {
        "country_options": country_options,
        "population_options": population_options,
        "year_options": year_options,
        "region_options": region_options,
        "total_samples": f"{data.TOTAL_SAMPLES:,}",
        "default_source": data.current_source(),
        "local_available": data.pf8_local is not None,
    }
