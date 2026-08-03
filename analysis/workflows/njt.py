"""
Neighbour-joining tree workflow.

Faithful to njt_pf8_anjl.ipynb: build a neighbour-joining tree with ``anjl``
(``dynamic_nj``) from the precomputed Pf8 mean-genotype distances, coloured by
population. The notebook builds the tree over all 24,409 QC-pass samples; for a
synchronous web request we build it on the *selected* samples instead, capped by
a size guard (anjl timing: n=2,000 ~0.5 s, n=5,000 ~11 s). Pick populations /
country / region to stay under the cap.
"""

from __future__ import annotations

import json
import time
from typing import Any

from .. import common
from ..base import Workflow, WorkflowResult
from ..registry import register

# Max samples for a synchronous NJ tree (build + browser-side rendering).
MAX_NJT_N = 5000


class NJTWorkflow(Workflow):
    name = "njt"
    label = "Neighbour-joining tree"
    description = (
        "Neighbour-joining tree (anjl) from the Pf8 mean-genotype distances for "
        "the selected samples, coloured by population. Filter to <= "
        f"{MAX_NJT_N:,} samples (e.g. by population/country)."
    )
    badge = "badge-amber"
    chart_kind = "tree"
    uses_sample_filters = True

    def get_input_schema(self) -> dict[str, Any]:
        return {"groups": []}

    def run(self, inputs: dict[str, Any]) -> WorkflowResult:
        import anjl

        t0 = time.time()
        mask, ids = common.resolve_samples_mask(
            inputs.get("sample_ids", "ALL"),
            inputs.get("country", "ALL"),
            bool(inputs.get("qc_only", True)),
            inputs.get("year", "ALL"),
            inputs.get("region", "ALL"),
            inputs.get("population", "ALL"),
        )
        n = int(mask.sum())
        common.guard_subset_size(n, MAX_NJT_N, "the neighbour-joining tree")

        # Sub-matrix (float32, diagonal zeroed) for the selected samples.
        dist = common.subset_distance_matrix(mask)
        z = anjl.dynamic_nj(dist, disallow_negative_distances=True)

        # Leaf metadata MUST be in the same order as the matrix rows (== ids).
        df_meta = common.ctx()["df_meta"]
        leaf = (
            df_meta[df_meta["Sample"].isin(set(ids))]
            .set_index("Sample")
            .loc[ids][["Population", "Country"]]
            .reset_index()
            .fillna("???")
        )

        cats = [p for p in common.POPULATION_ORDER if p in set(leaf["Population"])]
        fig = anjl.plot(
            z,
            leaf_data=leaf,
            color="Population",
            color_discrete_map=common.POPULATION_COLORS,
            category_orders={"Population": cats},
            hover_name="Sample",
            hover_data=["Country"],
            line_width=1,
            marker_size=3,
            count_sort=True,
            distance_sort=False,
            render_mode="svg",
            width=820,
            height=680,
        )
        # fig.to_json() handles numpy arrays -> clean JSON-serialisable dict.
        chart = json.loads(fig.to_json())

        # Small leaf table + downloadable membership list.
        import io
        buf = io.StringIO()
        leaf[["Sample", "Population", "Country"]].to_csv(buf, index=False)
        table_preview = (
            leaf["Population"].value_counts().rename_axis("Population")
            .reset_index(name="n").to_dict("records")
        )

        return WorkflowResult(
            chart=chart,
            table_preview=table_preview,
            meta={
                "n_samples": n,
                "populations": len(cats),
                "elapsed_s": round(time.time() - t0, 2),
            },
            file_name=f"Pf8_NJT_leaves_n{n}.csv",
            file_mime="text/csv",
            file_bytes=buf.getvalue().encode("utf-8"),
        )


register(NJTWorkflow())
