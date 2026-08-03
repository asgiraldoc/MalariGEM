"""
PCoA workflow — serves the precomputed genome-wide Pf8 PCoA.

Faithful to PCoA.ipynb: the eigendecomposition is run once over all QC-pass
samples (see ``analysis/precompute_pcoa.py``) and cached. This workflow loads the
cached coordinates and lets the user (a) choose which samples to display via the
shared metadata filters and (b) pick which two principal coordinates to plot.
There is no heavy per-request computation, so every call is instant.

The cache is QC-pass only (as in the notebook); non-QC samples have no
coordinates and are simply not shown.
"""

from __future__ import annotations

import io
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .. import common
from ..base import Workflow, WorkflowResult
from ..registry import register

CACHE_DIR = Path(__file__).resolve().parent.parent.parent / "cache"
NPZ_PATH = CACHE_DIR / "pcoa_qcpass.npz"

_cache: dict[str, Any] = {}


def _load() -> dict[str, Any]:
    """Lazily load the precomputed coordinates (once)."""
    if _cache:
        return _cache
    if not NPZ_PATH.exists():
        raise ValueError(
            "PCoA results are not precomputed yet. Run "
            "`python -m analysis.precompute_pcoa` once to build the cache."
        )
    data = np.load(NPZ_PATH, allow_pickle=False)
    coords = np.asarray(data["coords"])
    k = coords.shape[1]
    df = pd.DataFrame(coords, columns=[f"PC{i + 1}" for i in range(k)])
    df.insert(0, "Sample", data["ids"].astype(str))
    _cache["coords"] = df
    _cache["prop"] = np.asarray(data["prop"], dtype=float)
    _cache["k"] = k
    return _cache


class PCoAWorkflow(Workflow):
    name = "pcoa"
    label = "PCoA (precomputed, genome-wide)"
    description = (
        "Principal Coordinate Analysis over the precomputed Pf8 mean-genotype "
        "distance matrix (QC-pass samples). Filter by metadata to focus on a "
        "subset; choose which principal coordinates to plot."
    )
    badge = "badge-blue"
    chart_kind = "scatter"
    uses_sample_filters = True

    def get_input_schema(self) -> dict[str, Any]:
        try:
            k = _load()["k"]
        except Exception:
            k = 20  # cache not built yet; show a sensible default range
        pcs = [f"PC{i + 1}" for i in range(k)]
        return {
            "groups": [
                {"title": "Principal coordinates", "fields": [
                    {"name": "pc_x", "type": "select", "label": "X axis",
                     "options": pcs, "default": "PC1"},
                    {"name": "pc_y", "type": "select", "label": "Y axis",
                     "options": pcs, "default": "PC2"},
                ]},
            ]
        }

    def run(self, inputs: dict[str, Any]) -> WorkflowResult:
        t0 = time.time()
        cache = _load()
        coords: pd.DataFrame = cache["coords"]
        prop: np.ndarray = cache["prop"]
        k: int = cache["k"]

        pc_x = inputs.get("pc_x", "PC1")
        pc_y = inputs.get("pc_y", "PC2")
        if pc_x not in coords.columns or pc_y not in coords.columns:
            raise ValueError(f"Invalid PC selection: {pc_x!r}, {pc_y!r}")

        # Reuse app.resolve_target_samples for the metadata filters (single
        # source of filter logic).
        resolve = common.ctx()["resolve_target_samples"]
        ids = resolve(
            inputs.get("sample_ids", "ALL"),
            inputs.get("country", "ALL"),
            bool(inputs.get("qc_only", True)),
            inputs.get("year", "ALL"),
            inputs.get("region", "ALL"),
            inputs.get("population", "ALL"),
        )

        df_meta = common.ctx()["df_meta"]
        meta_cols = df_meta[["Sample", "Population", "Country"]]
        sel = (
            coords[coords["Sample"].isin(set(ids))]
            .merge(meta_cols, on="Sample", how="left")
        )
        if sel.empty:
            raise ValueError(
                "No precomputed (QC-pass) samples match those filters."
            )

        # One Plotly trace per population, in canonical west->east order.
        present = [p for p in common.POPULATION_ORDER
                   if p in set(sel["Population"].dropna())]
        extra = [p for p in sel["Population"].dropna().unique()
                 if p not in common.POPULATION_ORDER]
        traces = []
        for pop in present + list(extra):
            d = sel[sel["Population"] == pop]
            traces.append({
                "type": "scattergl",
                "mode": "markers",
                "name": str(pop),
                "x": d[pc_x].round(6).tolist(),
                "y": d[pc_y].round(6).tolist(),
                "text": [f"{s}<br>{c}" for s, c in
                         zip(d["Sample"], d["Country"].fillna(""))],
                "hovertemplate": (
                    "%{text}<br>" + pc_x + "=%{x:.4f}<br>"
                    + pc_y + "=%{y:.4f}<extra>" + str(pop) + "</extra>"
                ),
                "marker": {
                    "size": 5,
                    "color": common.POPULATION_COLORS.get(pop, "#888888"),
                    "line": {"width": 0.3, "color": "#333333"},
                },
            })

        xi = int(pc_x[2:]) - 1
        yi = int(pc_y[2:]) - 1
        xlab = f"{pc_x} ({prop[xi] * 100:.1f}%)" if xi < len(prop) else pc_x
        ylab = f"{pc_y} ({prop[yi] * 100:.1f}%)" if yi < len(prop) else pc_y
        layout = {
            "title": {"text": f"Pf8 PCoA — {len(sel):,} samples"},
            "xaxis": {"title": {"text": xlab}, "zeroline": False},
            "yaxis": {"title": {"text": ylab}, "zeroline": False},
            "legend": {"title": {"text": "Population"}},
            "hovermode": "closest",
            "template": "simple_white",
            "height": 540,
        }

        # Downloadable CSV: Sample, Population, Country, PC1..PCk for the selection.
        out_cols = ["Sample", "Population", "Country"] + [f"PC{i + 1}" for i in range(k)]
        buf = io.StringIO()
        sel.reindex(columns=out_cols).to_csv(buf, index=False)

        table_preview = (
            sel[["Sample", "Population", "Country", pc_x, pc_y]]
            .head(10).round(4).fillna("").to_dict("records")
        )
        meta = {
            "n_samples": int(len(sel)),
            "pc_x": xlab,
            "pc_y": ylab,
            "elapsed_s": round(time.time() - t0, 3),
        }
        return WorkflowResult(
            chart={"data": traces, "layout": layout},
            table_preview=table_preview,
            meta=meta,
            file_name=f"Pf8_PCoA_{pc_x}_vs_{pc_y}_n{len(sel)}.csv",
            file_mime="text/csv",
            file_bytes=buf.getvalue().encode("utf-8"),
        )


register(PCoAWorkflow())
