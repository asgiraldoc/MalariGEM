"""
Allele-frequency heatmap (net-new; concept from plot_frequencies_heatmap.ipynb).

Alternate-allele frequency per population for the variants in a region, rendered
as a heatmap (populations × variants). Uses the shared genotype loader + filters.
"""

from __future__ import annotations

import io
import time
from typing import Any

import numpy as np
import pandas as pd

from .. import common
from ..base import Workflow, WorkflowResult
from ..registry import register


def _ordered_pops(pops: np.ndarray) -> list[str]:
    present = [p for p in common.POPULATION_ORDER if p in set(pops)]
    extra = [p for p in pd.unique(pops) if p not in common.POPULATION_ORDER]
    return present + list(extra)


class FreqHeatmapWorkflow(Workflow):
    name = "freq_heatmap"
    label = "Allele-frequency heatmap"
    description = ("Alternate-allele frequency per population for the variants in a "
                   "region (heatmap).")
    badge = "badge-blue"
    chart_kind = "heatmap"
    uses_sample_filters = True

    def get_input_schema(self) -> dict[str, Any]:
        return {"groups": [
            common.region_sample_group(),
            {"title": "Variant filters", "fields": common.variant_filter_fields(n_snps=200)},
        ]}

    def run(self, inputs: dict[str, Any]) -> WorkflowResult:
        t0 = time.time()
        L = common.load_genotypes_for_analysis(inputs)
        g, positions = L["g"], L["positions"]
        pops = np.array(L["pops"])
        cats = _ordered_pops(pops)

        rows = []
        for p in cats:
            cols = np.where(pops == p)[0]
            ac = g.subset(sel1=cols.tolist()).count_alleles()
            tot = ac.sum(axis=1)
            alt = ac[:, 1:].sum(axis=1)
            with np.errstate(divide="ignore", invalid="ignore"):
                rows.append(np.where(tot > 0, alt / tot, np.nan))
        z = np.array(rows)  # populations × variants

        xlab = [f"{L['chrom']}:{int(p)}" for p in positions]
        trace = {
            "type": "heatmap", "z": z.tolist(), "x": xlab, "y": cats,
            "colorscale": "YlOrRd", "zmin": 0, "zmax": 1,
            "colorbar": {"title": "alt freq"},
            "hovertemplate": "%{y}<br>%{x}<br>alt freq %{z:.3f}<extra></extra>",
        }
        layout = {
            "margin": {"l": 80, "r": 20, "t": 10, "b": 90}, "template": "simple_white",
            "height": max(320, 42 * len(cats)),
            "xaxis": {"title": {"text": "Variant"}, "showticklabels": len(xlab) <= 50},
            "yaxis": {"title": {"text": "Population"}, "automargin": True},
        }

        out = pd.DataFrame(z.T, columns=cats)
        out.insert(0, "position", positions)
        out.insert(0, "chrom", L["chrom"])
        buf = io.StringIO()
        out.to_csv(buf, index=False)
        meta = {"region": L["region"], "n_variants": L["n_variants"],
                "n_samples": L["n_samples"], "populations": len(cats),
                "elapsed_s": round(time.time() - t0, 2)}
        return WorkflowResult(
            chart={"data": [trace], "layout": layout},
            table_preview=out.head(10).round(3).fillna("").to_dict("records"),
            meta=meta, file_name=f"Pf8_freq_heatmap_{L['chrom']}.csv",
            file_mime="text/csv", file_bytes=buf.getvalue().encode("utf-8"),
        )


register(FreqHeatmapWorkflow())
