"""
Pairwise Fst between populations (net-new; concept from
plot_pairwise_average_fst.ipynb / plot_fst_gwss.ipynb).

Weir & Cockerham Fst for every pair of populations present in the selection over
a region, shown as a heatmap. Uses the shared genotype loader + filters.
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


class FstWorkflow(Workflow):
    name = "fst"
    label = "Pairwise Fst"
    description = ("Weir & Cockerham Fst between populations for a region (heatmap). "
                   "Needs >= 2 populations with >= 2 samples each.")
    badge = "badge-amber"
    chart_kind = "heatmap"
    uses_sample_filters = True

    def get_input_schema(self) -> dict[str, Any]:
        return {"groups": [
            common.region_sample_group(),
            {"title": "Variant filters", "fields": common.variant_filter_fields()},
        ]}

    def run(self, inputs: dict[str, Any]) -> WorkflowResult:
        import allel
        t0 = time.time()
        L = common.load_genotypes_for_analysis(inputs)
        g = L["g"]
        pops = np.array(L["pops"])

        order = [p for p in common.POPULATION_ORDER if p in set(pops)]
        extra = [p for p in pd.unique(pops) if p not in common.POPULATION_ORDER]
        cats = [p for p in (order + list(extra)) if int((pops == p).sum()) >= 2]
        if len(cats) < 2:
            raise ValueError("Need at least 2 populations with >= 2 samples each. "
                             "Broaden the sample selection (e.g. population = ALL).")

        idxs = {p: np.where(pops == p)[0].tolist() for p in cats}
        n = len(cats)
        mat = np.full((n, n), np.nan)
        for i in range(n):
            mat[i, i] = 0.0
            for j in range(i + 1, n):
                a, b, c = allel.weir_cockerham_fst(g, [idxs[cats[i]], idxs[cats[j]]])
                den = np.nansum(a) + np.nansum(b) + np.nansum(c)
                fst = float(np.nansum(a) / den) if den > 0 else 0.0
                fst = max(0.0, fst)
                mat[i, j] = mat[j, i] = fst

        trace = {"type": "heatmap", "z": mat.tolist(), "x": cats, "y": cats,
                 "colorscale": "Viridis", "colorbar": {"title": "Fst"},
                 "hovertemplate": "%{y} vs %{x}<br>Fst %{z:.4f}<extra></extra>"}
        layout = {"margin": {"l": 80, "r": 20, "t": 10, "b": 80},
                  "template": "simple_white", "height": max(360, 64 * n),
                  "yaxis": {"autorange": "reversed", "automargin": True},
                  "xaxis": {"automargin": True}}

        df = pd.DataFrame(mat, index=cats, columns=cats).round(4)
        buf = io.StringIO()
        df.to_csv(buf)
        table = [{"population": cats[i], **{cats[j]: round(float(mat[i, j]), 4) for j in range(n)}}
                 for i in range(n)]
        meta = {"region": L["region"], "n_variants": L["n_variants"],
                "n_samples": L["n_samples"], "populations": n,
                "elapsed_s": round(time.time() - t0, 2)}
        return WorkflowResult(
            chart={"data": [trace], "layout": layout},
            table_preview=table, meta=meta,
            file_name=f"Pf8_pairwise_fst_{L['chrom']}.csv",
            file_mime="text/csv", file_bytes=buf.getvalue().encode("utf-8"),
        )


register(FstWorkflow())
