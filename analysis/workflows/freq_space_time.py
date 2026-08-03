"""
Frequencies over space & time (net-new; concept from
plot_frequencies_space_time.ipynb).

Mean alternate-allele frequency (across the region's SNPs) per population over
collection year — one line per population. Cohorts (population × year) below the
minimum size are dropped. Uses the shared genotype loader + filters.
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


class FreqSpaceTimeWorkflow(Workflow):
    name = "freq_space_time"
    label = "Frequencies over space & time"
    description = ("Mean alternate-allele frequency (across region SNPs) per "
                   "population over collection year.")
    badge = "badge-blue"
    chart_kind = "lines"
    uses_sample_filters = True

    def get_input_schema(self) -> dict[str, Any]:
        return {"groups": [
            common.region_sample_group(),
            {"title": "Variant filters", "fields": common.variant_filter_fields(n_snps=200)},
            {"title": "Cohorts", "fields": [
                {"name": "min_cohort", "type": "int", "label": "Min samples per cohort",
                 "default": 10, "min": 1, "hint": "Drop population×year cohorts smaller than this."},
            ]},
        ]}

    def run(self, inputs: dict[str, Any]) -> WorkflowResult:
        t0 = time.time()
        L = common.load_genotypes_for_analysis(inputs)
        g = L["g"]
        names = L["names"]
        pops = np.array(L["pops"])
        df_meta = common.ctx()["df_meta"]
        years = pd.to_numeric(
            df_meta.set_index("Sample").reindex(names)["Year"], errors="coerce"
        ).to_numpy()
        min_cohort = int(inputs.get("min_cohort", 10) or 1)

        order = [p for p in common.POPULATION_ORDER if p in set(pops)]
        extra = [p for p in pd.unique(pops) if p not in common.POPULATION_ORDER]
        cats = order + list(extra)

        traces, recs = [], []
        for p in cats:
            xs, ys = [], []
            pop_mask = pops == p
            yvals = years[pop_mask]
            valid_years = sorted({int(y) for y in yvals[~np.isnan(yvals)]})
            for yr in valid_years:
                cohort = np.where(pop_mask & (years == yr))[0]
                if cohort.size < min_cohort:
                    continue
                ac = g.subset(sel1=cohort.tolist()).count_alleles()
                tot = ac.sum()
                alt = ac[:, 1:].sum()
                if tot <= 0:
                    continue
                freq = float(alt / tot)
                xs.append(yr); ys.append(round(freq, 4))
                recs.append({"Population": p, "Year": yr, "n": int(cohort.size),
                             "mean_alt_freq": round(freq, 4)})
            if xs:
                traces.append({
                    "type": "scatter", "mode": "lines+markers", "name": str(p),
                    "x": xs, "y": ys,
                    "line": {"color": common.POPULATION_COLORS.get(p, "#888888")},
                    "marker": {"color": common.POPULATION_COLORS.get(p, "#888888")},
                    "hovertemplate": str(p) + "<br>%{x}: %{y:.3f}<extra></extra>",
                })
        if not traces:
            raise ValueError("No population×year cohort reaches the minimum size. "
                             "Lower 'Min samples per cohort' or broaden the selection.")

        layout = {"margin": {"l": 60, "r": 20, "t": 10, "b": 50}, "template": "simple_white",
                  "height": 480, "legend": {"title": {"text": "Population"}},
                  "xaxis": {"title": {"text": "Collection year"}},
                  "yaxis": {"title": {"text": "Mean alt-allele frequency"}, "range": [0, 1]}}

        out = pd.DataFrame(recs)
        buf = io.StringIO()
        out.to_csv(buf, index=False)
        meta = {"region": L["region"], "n_variants": L["n_variants"],
                "n_samples": L["n_samples"], "cohorts": len(recs),
                "elapsed_s": round(time.time() - t0, 2)}
        return WorkflowResult(
            chart={"data": traces, "layout": layout},
            table_preview=out.head(15).to_dict("records"), meta=meta,
            file_name=f"Pf8_freq_space_time_{L['chrom']}.csv",
            file_mime="text/csv", file_bytes=buf.getvalue().encode("utf-8"),
        )


register(FreqSpaceTimeWorkflow())
