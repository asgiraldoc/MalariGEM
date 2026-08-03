"""
Fws workflow — within-host diversity (Fws) per population.

Faithful to Pf8_fws_figure_public_notebook.ipynb: load the sample-level Fws table,
keep QC-pass samples (here generalised to any metadata filter), and show the
per-population distribution as a box plot plus a summary table (mean / median /
min / max). Lightweight: no heavy computation.
"""

from __future__ import annotations

import io
import time
from typing import Any

import numpy as np

from .. import common
from ..base import Workflow, WorkflowResult
from ..registry import register


class FwsWorkflow(Workflow):
    name = "fws"
    label = "Fws (within-host diversity) by population"
    description = (
        "Distribution of Fws (within-host diversity / inbreeding) per population "
        "for the selected samples. Lower Fws indicates mixed-strain infections."
    )
    badge = "badge-green"
    chart_kind = "box"
    uses_sample_filters = True

    def get_input_schema(self) -> dict[str, Any]:
        return {
            "groups": [
                {"title": "Display", "fields": [
                    {"name": "show_outliers", "type": "bool",
                     "label": "Show outliers", "default": False},
                ]},
            ]
        }

    def run(self, inputs: dict[str, Any]) -> WorkflowResult:
        t0 = time.time()
        fws = common.load_fws_table()
        fws_cols = [c for c in fws.columns if c.lower() == "fws"]
        if not fws_cols:
            raise ValueError(f"No 'Fws' column in the Fws table (got {list(fws.columns)}).")
        fws_col = fws_cols[0]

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
        sel = (
            df_meta[df_meta["Sample"].isin(set(ids))][["Sample", "Population", "Country"]]
            .merge(fws[["Sample", fws_col]], on="Sample", how="left")
            .rename(columns={fws_col: "Fws"})
            .dropna(subset=["Fws"])
        )
        if sel.empty:
            raise ValueError("No Fws values for the selected samples.")

        show_outliers = bool(inputs.get("show_outliers", False))
        present = [p for p in common.POPULATION_ORDER
                   if p in set(sel["Population"].dropna())]
        extra = [p for p in sel["Population"].dropna().unique()
                 if p not in common.POPULATION_ORDER]

        traces, summary = [], []
        for pop in present + list(extra):
            vals = sel.loc[sel["Population"] == pop, "Fws"].to_numpy(dtype=float)
            if vals.size == 0:
                continue
            traces.append({
                "type": "box",
                "name": str(pop),
                "y": [float(v) for v in vals],
                "boxpoints": "outliers" if show_outliers else False,
                "marker": {"color": common.POPULATION_COLORS.get(pop, "#888888")},
                "line": {"color": "#333333"},
            })
            summary.append({
                "Population": pop,
                "n": int(vals.size),
                "mean": round(float(np.nanmean(vals)), 3),
                "median": round(float(np.nanmedian(vals)), 3),
                "min": round(float(np.nanmin(vals)), 3),
                "max": round(float(np.nanmax(vals)), 3),
            })

        layout = {
            "title": {"text": f"Pf8 Fws by population — {len(sel):,} samples"},
            "yaxis": {"title": {"text": "Fws"}, "range": [0, 1]},
            "xaxis": {"title": {"text": "Population"}},
            "template": "simple_white",
            "height": 540,
            "showlegend": False,
        }

        buf = io.StringIO()
        sel[["Sample", "Population", "Country", "Fws"]].to_csv(buf, index=False)

        return WorkflowResult(
            chart={"data": traces, "layout": layout},
            table_preview=summary,
            meta={
                "n_samples": int(len(sel)),
                "populations": len(traces),
                "elapsed_s": round(time.time() - t0, 3),
            },
            file_name=f"Pf8_Fws_n{len(sel)}.csv",
            file_mime="text/csv",
            file_bytes=buf.getvalue().encode("utf-8"),
        )


register(FwsWorkflow())
