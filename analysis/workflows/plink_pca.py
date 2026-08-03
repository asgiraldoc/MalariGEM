"""
PLINK2 PCA workflow (net-new, explicitly approved beyond the notebooks).

Recomputes a PCA *from genotypes* with PLINK2 for a user-selected set of samples
and a genomic region, exposing the variant-level knobs that PCoA cannot offer:
variant type (SNP / indel / both), biallelic-only, PASS-only, MAF, missingness,
SNP thinning, and LD pruning. Sample selection reuses the shared metadata filters
plus a pasted ID list and/or an uploaded CSV/TXT of IDs.

Pipeline: slice ``variant_calls`` to the region (+ cheap 1D variant filters) ->
thin to ``n_snps`` -> load genotypes for the selected samples -> write a VCF ->
PLINK2 ``--max-alleles 2 --maf --geno [--indep-pairwise]`` -> PLINK2 ``--pca`` ->
parse ``.eigenvec`` / ``.eigenval``.

Because the genotypes are thinned before loading, this stays synchronous; it is
region/sample-scoped rather than full genome × all samples.
"""

from __future__ import annotations

import io
import shutil
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .. import common
from ..base import Workflow, WorkflowResult
from ..registry import register


def _parse_id_list(text: str) -> list[str]:
    """Parse sample IDs from pasted text or an uploaded CSV/TXT blob."""
    if not text:
        return []
    out: list[str] = []
    for token in text.replace("\t", ",").replace("\n", ",").replace(" ", ",").split(","):
        tok = token.strip().strip('"').strip("'")
        if tok and tok.lower() not in {"sample", "sample_id", "id", "samples"}:
            out.append(tok)
    return out


class PlinkPCAWorkflow(Workflow):
    name = "plink_pca"
    label = "PCA (recomputed with PLINK2)"
    description = (
        "Recompute a PCA from genotypes with PLINK2 for the selected samples and "
        "region, with variant filters (type, biallelic, PASS, MAF, missingness, "
        "thinning, LD-pruning). Paste sample IDs or upload a CSV."
    )
    badge = "badge-red"
    chart_kind = "scatter"
    uses_sample_filters = True

    def get_input_schema(self) -> dict[str, Any]:
        return {
            "groups": [
                {"title": "Region", "fields": [
                    {"name": "locus", "type": "text", "label": "Region / gene / contig",
                     "default": "Pf3D7_07_v3",
                     "hint": "Contig (e.g. Pf3D7_07_v3), gene name/ID, or chrom:start-end"},
                ]},
                {"title": "Variant filters",
                 "fields": common.variant_filter_fields(ld_prune=True)},
                {"title": "PCA options", "fields": [
                    {"name": "n_components", "type": "int", "label": "Components",
                     "default": 10, "min": 2, "max": 20},
                ]},
            ]
        }

    # ----- sample + region resolution -------------------------------------
    def _resolve_samples(self, inputs: dict[str, Any]) -> list[str]:
        text = str(inputs.get("sample_ids", "ALL") or "ALL")
        csv_ids = _parse_id_list(str(inputs.get("ids_csv", "") or ""))
        if csv_ids:
            base = [] if text.strip().upper() == "ALL" else _parse_id_list(text)
            effective = ",".join(base + csv_ids) if (base or csv_ids) else "ALL"
        else:
            effective = text
        resolve = common.ctx()["resolve_target_samples"]
        return resolve(
            effective,
            inputs.get("country", "ALL"),
            bool(inputs.get("qc_only", True)),
            inputs.get("year", "ALL"),
            inputs.get("region", "ALL"),     # Admin level 1 (shared filter)
            inputs.get("population", "ALL"),
        )

    def _resolve_region(self, locus: str):
        pf8 = common.get_pf8()
        smart = common.ctx()["smart_parse_region"]
        locus = (locus or "").strip()
        if not locus:
            raise ValueError("A region / gene / contig is required.")
        contigs = list(getattr(pf8, "contigs", []))
        if locus in contigs:
            return locus, None, None
        _, chrom, start, end = smart(locus)
        return chrom, int(start), int(end)

    # ----- main -----------------------------------------------------------
    def run(self, inputs: dict[str, Any]) -> WorkflowResult:
        t0 = time.time()
        pf8 = common.get_pf8()
        df_meta = common.ctx()["df_meta"]

        ids = self._resolve_samples(inputs)
        chrom, start, end = self._resolve_region(inputs.get("locus", ""))

        variant_type = inputs.get("variant_type", "SNP")
        biallelic_only = bool(inputs.get("biallelic_only", True))
        pass_only = bool(inputs.get("pass_only", True))
        n_snps = int(inputs.get("n_snps", 2000) or 0)
        min_maf = float(inputs.get("min_maf", 0.01) or 0.0)
        max_missing = float(inputs.get("max_missing", 0.1) or 1.0)
        max_sample_missing = float(inputs.get("max_sample_missing", 0.1) or 1.0)
        ld_prune = bool(inputs.get("ld_prune", True))
        ld_r2 = float(inputs.get("ld_r2", 0.1) or 0.1)
        ld_window = int(inputs.get("ld_window", 100) or 100)
        ld_step = int(inputs.get("ld_step", 20) or 20)
        n_components = int(inputs.get("n_components", 10) or 10)

        # --- cheap 1D variant filtering over the region ---
        ds = pf8.variant_calls()
        vchrom = ds["variant_chrom"].values
        vpos = ds["variant_position"].values
        vmask = vchrom == chrom
        if start is not None:
            vmask &= (vpos >= start) & (vpos <= end)
        if variant_type in ("SNP", "indel") and "variant_is_snp" in ds:
            is_snp = ds["variant_is_snp"].values
            vmask &= is_snp if variant_type == "SNP" else ~is_snp
        if pass_only and "variant_filter_pass" in ds:
            vmask &= ds["variant_filter_pass"].values
        if biallelic_only and "variant_numalt" in ds:
            vmask &= ds["variant_numalt"].values == 1

        var_idx = np.flatnonzero(vmask)
        if var_idx.size < n_components + 1:
            raise ValueError(
                f"Only {var_idx.size} variants pass the region/type filters — too "
                f"few for {n_components} components. Widen the region or relax filters."
            )
        # Thin (evenly spaced) before loading genotypes, to stay synchronous.
        if n_snps and var_idx.size > n_snps:
            pick = np.unique(np.linspace(0, var_idx.size - 1, n_snps).astype(int))
            var_idx = var_idx[pick]

        # --- map samples to dataset columns ---
        all_samples = ds["sample_id"].values
        sample_pos = pd.Index(all_samples).get_indexer(ids)
        keep = sample_pos >= 0
        sample_idx = sample_pos[keep].tolist()
        names = [s for s, k in zip(ids, keep) if k]
        if len(sample_idx) < 3:
            raise ValueError("Fewer than 3 selected samples are present in the callset.")

        # --- load genotypes only for the thinned variants x selected samples ---
        positions = vpos[var_idx]
        ref = ds["variant_allele"][var_idx, 0].values
        alts = ds["variant_allele"][var_idx, 1:4].values
        gt = ds["call_genotype"][var_idx][:, sample_idx, :].values  # (n_var, n_samp, 2)

        # --- write a minimal VCF ---
        workdir = tempfile.mkdtemp(prefix="plinkpca_")
        try:
            vcf_path = Path(workdir) / "in.vcf"
            # Shared writer — identical on-disk encoding as every other PLINK2 path.
            common.write_minimal_vcf(vcf_path, chrom, positions, ref, alts, gt, names)

            base_args = [
                "--vcf", "in.vcf", "--allow-extra-chr",
                "--set-all-var-ids", "@:#", "--max-alleles", "2",
            ]
            if min_maf > 0:
                base_args += ["--maf", str(min_maf)]
            if max_missing < 1:
                base_args += ["--geno", str(max_missing)]
            if max_sample_missing < 1:
                base_args += ["--mind", str(max_sample_missing)]

            extract_file = None
            if ld_prune:
                common.run_plink2(
                    base_args + ["--indep-pairwise", str(ld_window), str(ld_step),
                                 str(ld_r2), "--out", "prune"],
                    cwd=workdir,
                )
                prune_in = Path(workdir) / "prune.prune.in"
                if not prune_in.exists() or prune_in.stat().st_size == 0:
                    raise ValueError(
                        "LD pruning removed all variants. Relax the LD r² / MAF "
                        "filters or widen the region."
                    )
                extract_file = "prune.prune.in"

            # PCA step with automatic recovery from sparse-data failures. A NaN
            # GRM happens when two retained samples share no non-missing sites;
            # --mind on its own cannot prevent it, so we escalate missingness
            # strictness (--mind/--geno) until plink2 succeeds.
            attempts = [(max_sample_missing, max_missing)]
            for fallback in [(0.05, 0.05), (0.02, 0.02), (0.02, 0.01)]:
                if fallback not in attempts:
                    attempts.append(fallback)

            last_err = None
            for mind, geno in attempts:
                pca_args = ["--vcf", "in.vcf", "--allow-extra-chr",
                            "--set-all-var-ids", "@:#", "--max-alleles", "2"]
                if extract_file:
                    pca_args += ["--extract", extract_file]
                elif min_maf > 0:
                    pca_args += ["--maf", str(min_maf)]
                if geno < 1:
                    pca_args += ["--geno", str(geno)]
                if mind < 1:
                    pca_args += ["--mind", str(mind)]
                pca_args += ["--pca", str(n_components), "--out", "pca"]
                try:
                    common.run_plink2(pca_args, cwd=workdir)
                    last_err = None
                    break
                except ValueError as exc:
                    last_err = exc
                    msg = str(exc).lower()
                    recoverable = (
                        "nan value present in grm" in msg
                        or "fewer than" in msg
                        or "no variants remaining" in msg
                        or "all variants" in msg
                        or "samples remaining" in msg
                    )
                    if recoverable:
                        continue
                    raise
            if last_err is not None:
                raise ValueError(
                    "PCA could not be computed: the selected samples share too "
                    "little overlapping non-missing genotype data (sparse calls), "
                    "even after stricter missingness filtering. Try increasing "
                    "'Max SNPs', lowering the 'Max sample/variant missing "
                    "fraction', widening the region, or choosing samples with more "
                    f"complete data. (plink2: {str(last_err)[-180:]})"
                )

            evec = pd.read_csv(Path(workdir) / "pca.eigenvec", sep=r"\s+", dtype=str)
            eval_vals = np.loadtxt(Path(workdir) / "pca.eigenval", ndmin=1)
        finally:
            shutil.rmtree(workdir, ignore_errors=True)

        # eigenvec header is "#FID IID PC1.." or "#IID PC1..". Normalise: strip the
        # leading '#', identify the sample-ID column, coerce PCs to float.
        evec.columns = [c.lstrip("#") for c in evec.columns]
        pc_cols = [c for c in evec.columns if c.upper().startswith("PC")]
        if "IID" in evec.columns:
            id_col = "IID"
        elif "FID" in evec.columns:
            id_col = "FID"
        else:
            id_col = next(c for c in evec.columns if c not in pc_cols)
        evec = evec.rename(columns={id_col: "Sample"})
        evec["Sample"] = evec["Sample"].astype(str)
        for c in pc_cols:
            evec[c] = pd.to_numeric(evec[c], errors="coerce")
        evec = evec.merge(df_meta[["Sample", "Population", "Country"]],
                          on="Sample", how="left")
        var_explained = (eval_vals / eval_vals.sum() * 100.0) if eval_vals.sum() else eval_vals

        pcx, pcy = pc_cols[0], (pc_cols[1] if len(pc_cols) > 1 else pc_cols[0])
        present = [p for p in common.POPULATION_ORDER if p in set(evec["Population"].dropna())]
        extra = [p for p in evec["Population"].dropna().unique()
                 if p not in common.POPULATION_ORDER]
        traces = []
        for pop in present + list(extra):
            d = evec[evec["Population"] == pop]
            traces.append({
                "type": "scattergl", "mode": "markers", "name": str(pop),
                "x": d[pcx].round(5).tolist(), "y": d[pcy].round(5).tolist(),
                "text": [f"{s}<br>{c}" for s, c in zip(d["Sample"], d["Country"].fillna(""))],
                "hovertemplate": "%{text}<extra>" + str(pop) + "</extra>",
                "marker": {"size": 6, "color": common.POPULATION_COLORS.get(pop, "#888888"),
                           "line": {"width": 0.3, "color": "#333333"}},
            })
        xlab = f"{pcx} ({var_explained[0]:.1f}%)"
        ylab = f"{pcy} ({var_explained[1]:.1f}%)" if len(var_explained) > 1 else pcy
        layout = {
            "title": {"text": f"PLINK2 PCA — {len(evec):,} samples, {chrom}"},
            "xaxis": {"title": {"text": xlab}, "zeroline": False},
            "yaxis": {"title": {"text": ylab}, "zeroline": False},
            "legend": {"title": {"text": "Population"}},
            "hovermode": "closest", "template": "simple_white", "height": 540,
        }

        buf = io.StringIO()
        out_cols = ["Sample", "Population", "Country"] + pc_cols
        evec.reindex(columns=out_cols).to_csv(buf, index=False)
        table_preview = (
            evec[["Sample", "Population", "Country", pcx, pcy]]
            .head(10).round(4).fillna("").to_dict("records")
        )
        meta = {
            "n_samples": int(len(evec)),
            "n_variants_used": int(var_idx.size),
            "ld_pruned": ld_prune,
            "region": chrom if start is None else f"{chrom}:{start}-{end}",
            "var_explained_pc12": [round(float(v), 2) for v in var_explained[:2]],
            "elapsed_s": round(time.time() - t0, 2),
        }
        return WorkflowResult(
            chart={"data": traces, "layout": layout},
            table_preview=table_preview,
            meta=meta,
            file_name=f"Pf8_PLINK2_PCA_{chrom}_n{len(evec)}.csv",
            file_mime="text/csv",
            file_bytes=buf.getvalue().encode("utf-8"),
        )


register(PlinkPCAWorkflow())
