"""
Diversity workflow (net-new; concept from plot_diversity.ipynb /
plot_heterozygosity.ipynb).

Per-population nucleotide diversity (pi), Tajima's D, gene diversity (expected
heterozygosity) and segregating sites over a region. Bar chart of pi + a table
with every metric. Uses the shared genotype loader + filters.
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


class DiversityWorkflow(Workflow):
    name = "diversity"
    label = "Diversity (π, Tajima's D)"
    description = ("Nucleotide diversity (π), Tajima's D, gene diversity and "
                   "segregating sites per population over a region.")
    badge = "badge-green"
    chart_kind = "bar"
    uses_sample_filters = True

    def get_input_schema(self) -> dict[str, Any]:
        return {"groups": [
            common.region_sample_group(),
            # diversity wants all sites: no thinning, no LD pruning by default.
            {"title": "Variant filters",
             "fields": common.variant_filter_fields(n_snps=0, ld_prune=False, min_maf=0.0)},
        ]}

    def run(self, inputs: dict[str, Any]) -> WorkflowResult:
        import allel
        t0 = time.time()
        L = common.load_genotypes_for_analysis(inputs)
        g, pos = L["g"], L["positions"]
        pops = np.array(L["pops"])

        order = [p for p in common.POPULATION_ORDER if p in set(pops)]
        extra = [p for p in pd.unique(pops) if p not in common.POPULATION_ORDER]
        cats = [p for p in (order + list(extra)) if int((pops == p).sum()) >= 2]
        if not cats:
            raise ValueError("Need at least one population with >= 2 samples.")

        rows = []
        for p in cats:
            cols = np.where(pops == p)[0].tolist()
            ac = g.subset(sel1=cols).count_alleles()
            try:
                pi = float(allel.sequence_diversity(pos, ac))
            except Exception:
                pi = float("nan")
            try:
                td = float(allel.tajima_d(ac, pos=pos, min_sites=3))
            except Exception:
                td = float("nan")
            with np.errstate(divide="ignore", invalid="ignore"):
                af = ac.to_frequencies()
            gene_div = float(np.nanmean(1.0 - np.nansum(af ** 2, axis=1)))
            rows.append({
                "Population": p, "n": len(cols),
                "pi": round(pi, 6), "tajima_d": round(td, 4),
                "gene_diversity": round(gene_div, 4),
                "segregating_sites": int(ac.count_segregating()),
            })
        df = pd.DataFrame(rows)

        trace = {"type": "bar", "x": df["Population"].tolist(), "y": df["pi"].tolist(),
                 "marker": {"color": [common.POPULATION_COLORS.get(p, "#888888")
                                      for p in df["Population"]]},
                 "hovertemplate": "%{x}<br>π = %{y:.3g}<extra></extra>"}
        layout = {"margin": {"l": 70, "r": 20, "t": 10, "b": 60}, "template": "simple_white",
                  "height": 460, "yaxis": {"title": {"text": "Nucleotide diversity (π)"},
                                           "automargin": True},
                  "xaxis": {"title": {"text": "Population"}}}

        buf = io.StringIO()
        df.to_csv(buf, index=False)
        meta = {"region": L["region"], "n_variants": L["n_variants"],
                "n_samples": L["n_samples"], "populations": len(cats),
                "elapsed_s": round(time.time() - t0, 2)}
        return WorkflowResult(
            chart={"data": [trace], "layout": layout},
            table_preview=df.to_dict("records"), meta=meta,
            file_name=f"Pf8_diversity_{L['chrom']}.csv",
            file_mime="text/csv", file_bytes=buf.getvalue().encode("utf-8"),
        )


register(DiversityWorkflow())
