"""
Haplotype network workflow (net-new, advanced; concept from
plot_haplotype_networks.ipynb / plot_haplotype_clustering.ipynb).

Builds a neighbour-joining network of per-sample haplotypes over a region
(pairwise Hamming distance -> anjl dynamic NJ), coloured by population. Uses the
shared genotype loader + filters.
"""

from __future__ import annotations

import io
import json
import time
from typing import Any

import numpy as np
import pandas as pd

from .. import common
from ..base import Workflow, WorkflowResult
from ..registry import register

MAX_HAP_N = 3000


class HaplotypeNetworkWorkflow(Workflow):
    name = "haplotype_network"
    label = "Haplotype network"
    description = ("Neighbour-joining network of per-sample haplotypes over a "
                   "region, coloured by population. Filter to <= "
                   f"{MAX_HAP_N:,} samples.")
    badge = "badge-amber"
    chart_kind = "tree"
    uses_sample_filters = True

    def get_input_schema(self) -> dict[str, Any]:
        return {"groups": [
            common.region_sample_group(),
            {"title": "Variant filters",
             "fields": common.variant_filter_fields(n_snps=500, ld_prune=False)},
        ]}

    def run(self, inputs: dict[str, Any]) -> WorkflowResult:
        import allel
        import anjl
        from scipy.spatial.distance import squareform

        t0 = time.time()
        L = common.load_genotypes_for_analysis(inputs, max_samples=MAX_HAP_N)
        g = L["g"]
        names, pops = L["names"], L["pops"]

        # Haploid haplotype per sample, then pairwise Hamming distance between samples.
        h = allel.HaplotypeArray(np.asarray(g)[:, :, 0])
        dist = allel.pairwise_distance(h, metric="hamming")
        dmat = squareform(dist).astype("float32")
        np.fill_diagonal(dmat, 0.0)

        z = anjl.dynamic_nj(dmat, disallow_negative_distances=True)
        leaf = pd.DataFrame({"Sample": names, "Population": pops})
        cats = [p for p in common.POPULATION_ORDER if p in set(pops)]
        fig = anjl.plot(
            z, leaf_data=leaf, color="Population",
            color_discrete_map=common.POPULATION_COLORS,
            category_orders={"Population": cats},
            hover_name="Sample", line_width=1, marker_size=4,
            count_sort=True, distance_sort=False, render_mode="svg",
            width=820, height=680,
        )
        chart = json.loads(fig.to_json())

        buf = io.StringIO()
        leaf.to_csv(buf, index=False)
        table = (leaf["Population"].value_counts().rename_axis("Population")
                 .reset_index(name="n").to_dict("records"))
        meta = {"region": L["region"], "n_variants": L["n_variants"],
                "n_samples": L["n_samples"], "populations": len(cats),
                "elapsed_s": round(time.time() - t0, 2)}
        return WorkflowResult(
            chart=chart, table_preview=table, meta=meta,
            file_name=f"Pf8_haplotype_network_{L['chrom']}.csv",
            file_mime="text/csv", file_bytes=buf.getvalue().encode("utf-8"),
        )


register(HaplotypeNetworkWorkflow())
