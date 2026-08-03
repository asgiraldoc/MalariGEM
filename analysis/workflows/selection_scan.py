"""
Selection scan workflow (net-new, advanced; concept from plot_h12_h1x.ipynb /
plot_ihs_gwss.ipynb).

Windowed Garud H statistics (H1 / H12 / H123) or standardized iHS across a region,
computed from haploid P. falciparum haplotypes (one allele per sample). Uses the
shared genotype loader + filters.

Note: XP-EHH (a two-population statistic) is intentionally not included here yet;
it needs a dedicated two-cohort design and will be added separately.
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

MAX_SCAN_N = 8000


class SelectionScanWorkflow(Workflow):
    name = "selection_scan"
    label = "Selection scan (H12 / iHS)"
    description = ("Windowed Garud H (H1/H12/H123) or standardized iHS across a "
                   "region, from haploid Pf haplotypes.")
    badge = "badge-red"
    chart_kind = "scan"
    uses_sample_filters = True

    def get_input_schema(self) -> dict[str, Any]:
        return {"groups": [
            common.region_sample_group(default_locus="Pf3D7_13_v3:1700000-1800000"),
            {"title": "Variant filters",
             "fields": common.variant_filter_fields(n_snps=0, ld_prune=False)},
            {"title": "Scan", "fields": [
                {"name": "statistic", "type": "select", "label": "Statistic",
                 "options": ["H12", "H1", "H123", "iHS"], "default": "H12"},
                {"name": "window", "type": "int", "label": "Window (SNPs, H stats)",
                 "default": 200, "min": 10, "step": 10},
            ]},
        ]}

    def run(self, inputs: dict[str, Any]) -> WorkflowResult:
        import allel
        t0 = time.time()
        L = common.load_genotypes_for_analysis(inputs, max_samples=MAX_SCAN_N)
        g, pos = L["g"], L["positions"]
        # Haploid call per sample (Pf is haploid; stored diploid homozygous).
        h = allel.HaplotypeArray(np.asarray(g)[:, :, 0])
        stat = inputs.get("statistic", "H12")
        window = int(inputs.get("window", 200) or 200)

        if stat in ("H1", "H12", "H123"):
            if h.shape[0] < window:
                window = max(10, h.shape[0] // 2)
            h1, h12, h123, _ = allel.moving_garud_h(h, size=window)
            vals = {"H1": h1, "H12": h12, "H123": h123}[stat]
            n_win = len(vals)
            mids = [int(pos[min(i * window + window // 2, len(pos) - 1)]) for i in range(n_win)]
            x, y, ylab = mids, [float(v) for v in vals], stat
            mode, kind = "lines+markers", "scatter"
            table = [{"window": i + 1, "mid_position": mids[i], stat: round(y[i], 4)}
                     for i in range(n_win)]
            out = pd.DataFrame(table)
        else:  # iHS
            ac = h.count_alleles()
            try:
                raw = allel.ihs(h, pos, include_edges=True)
                std = allel.standardize_by_allele_count(raw, ac[:, 1])[0]
            except Exception as exc:
                raise ValueError(
                    "iHS could not be computed for this region/selection "
                    f"({exc}). Try a larger region, more samples, or use an H statistic."
                )
            y = np.abs(std)
            mask = np.isfinite(y)
            x = [int(p) for p in pos[mask]]
            y = [float(v) for v in y[mask]]
            ylab = "|iHS| (standardized)"
            mode, kind = "markers", "scattergl"
            out = pd.DataFrame({"position": x, "abs_ihs": np.round(y, 4)})
            table = out.head(12).to_dict("records")

        trace = {"type": kind, "mode": mode, "x": x, "y": y,
                 "marker": {"color": "#b91c1c", "size": 5}, "line": {"color": "#b91c1c"},
                 "hovertemplate": L["chrom"] + ":%{x}<br>" + ylab + " = %{y:.3f}<extra></extra>"}
        layout = {"margin": {"l": 60, "r": 20, "t": 10, "b": 50}, "template": "simple_white",
                  "height": 460, "xaxis": {"title": {"text": "Position (" + L["chrom"] + ")"}},
                  "yaxis": {"title": {"text": ylab}, "automargin": True}}

        buf = io.StringIO()
        out.to_csv(buf, index=False)
        meta = {"statistic": stat, "region": L["region"], "n_variants": L["n_variants"],
                "n_samples": L["n_samples"], "elapsed_s": round(time.time() - t0, 2)}
        return WorkflowResult(
            chart={"data": [trace], "layout": layout},
            table_preview=table, meta=meta,
            file_name=f"Pf8_selscan_{stat}_{L['chrom']}.csv",
            file_mime="text/csv", file_bytes=buf.getvalue().encode("utf-8"),
        )


register(SelectionScanWorkflow())
