"""
Shared building blocks for the Pf8 analysis workflows.

This module deduplicates the preprocessing that recurs across the Pf8 notebooks
(PCoA, NJT, Fws, ...):

* the canonical 10-population order / colour / full-name maps (byte-identical
  across PCoA.ipynb, njt_pf8_anjl.ipynb, Pf8_fws_*.ipynb, the barplot, the map
  and the summary table);
* the shared sample-filter schema block;
* ``resolve_samples_mask()`` -- a companion to ``app.resolve_target_samples``
  that returns a boolean mask aligned to the ``sample_metadata()`` row order,
  which is what the precomputed distance matrix is indexed by;
* a synchronous size guard for O(n^2)/O(n^3) genome-wide analyses.

The heavy data-access objects (the ``Pf8`` client and the cached metadata) and
the existing region/sample helpers from ``app.py`` are injected via
``init_context`` to avoid duplicating them or creating an import cycle.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd

# Local cache directory for downloaded Sanger artifacts and precomputed results.
CACHE_DIR = Path(__file__).resolve().parent.parent / "cache"
DISTANCE_MATRIX_PATH = CACHE_DIR / "Pf8_mean_genotype_distance.npy"
FWS_URL = "https://pf8-release.cog.sanger.ac.uk/Pf8_fws.tsv"
FWS_PATH = CACHE_DIR / "Pf8_fws.tsv"

# ----------------------------------------------------------------------------
# Canonical Pf8 sub-population maps (west -> east order), shared by notebooks.
# ----------------------------------------------------------------------------
POPULATION_ORDER: list[str] = [
    "SA", "AF-W", "AF-C", "AF-NE", "AF-E",
    "AS-S-E", "AS-S-FE", "AS-SE-W", "AS-SE-E", "OC-NG",
]

POPULATION_COLORS: dict[str, str] = {
    "SA": "#4daf4a",
    "AF-W": "#e31a1c",
    "AF-C": "#fd8d3c",
    "AF-NE": "#bb8129",
    "AF-E": "#fecc5c",
    "AS-S-E": "#dfc0eb",
    "AS-S-FE": "#984ea3",
    "AS-SE-W": "#9ecae1",
    "AS-SE-E": "#3182bd",
    "OC-NG": "#f781bf",
}

POPULATION_NAMES: dict[str, str] = {
    "SA": "South America",
    "AF-W": "West Africa",
    "AF-C": "Central Africa",
    "AF-NE": "Northeast Africa",
    "AF-E": "East Africa",
    "AS-S-E": "Eastern South Asia",
    "AS-S-FE": "Far-Eastern South Asia",
    "AS-SE-W": "Western Southeast Asia",
    "AS-SE-E": "Eastern Southeast Asia",
    "OC-NG": "Oceania / New Guinea",
}

# ----------------------------------------------------------------------------
# Injected context (populated once at startup by app.py via init_context()).
# ----------------------------------------------------------------------------
_ctx: dict[str, Any] = {}


def init_context(
    *,
    get_pf8: Callable[..., Any],
    df_meta: pd.DataFrame,
    resolve_target_samples: Callable[..., list[str]],
    smart_parse_region: Callable[..., tuple],
) -> None:
    """Wire in the live objects/helpers owned by app.py.

    ``get_pf8`` is a resolver returning the Pf8 client for the *current request's*
    data source (local/cloud); call it fresh per request rather than caching the
    client, so the per-query source toggle is honoured."""
    _ctx["get_pf8"] = get_pf8
    _ctx["df_meta"] = df_meta
    _ctx["resolve_target_samples"] = resolve_target_samples
    _ctx["smart_parse_region"] = smart_parse_region


def ctx() -> dict[str, Any]:
    if "df_meta" not in _ctx:
        raise RuntimeError("analysis.common.init_context() has not been called")
    return _ctx


def get_pf8() -> Any:
    """The Pf8 client for the current request's data source (local/cloud)."""
    return ctx()["get_pf8"]()


# ----------------------------------------------------------------------------
# Shared sample-filter schema block (mirrors resolve_target_samples params).
# ----------------------------------------------------------------------------
def sample_filter_fields() -> list[dict[str, Any]]:
    """Build the standard sample-filter form fields from the cached metadata."""
    df = ctx()["df_meta"]

    countries = sorted(df["Country"].dropna().unique().tolist()) if "Country" in df.columns else []
    present_pops = set(df["Population"].dropna().unique()) if "Population" in df.columns else set()
    pops = [p for p in POPULATION_ORDER if p in present_pops]
    years = (
        sorted(df["Year"].dropna().unique().astype(int).tolist())
        if "Year" in df.columns else []
    )
    regions = (
        sorted(df["Admin level 1"].dropna().unique().tolist())
        if "Admin level 1" in df.columns else []
    )

    def sel(name: str, label: str, options: list[str], hint: str | None = None):
        return {"name": name, "type": "select", "label": label,
                "options": options, "default": "ALL", "hint": hint}

    # Population is a colour-coded category: attach the canonical colours so the
    # frontend renders each option with its swatch (reused by every workflow).
    pop_field = sel("population", "Population", ["ALL"] + pops)
    pop_field["option_colors"] = {p: POPULATION_COLORS.get(p, "#888888") for p in pops}

    return [
        pop_field,
        sel("country", "Country", ["ALL"] + countries),
        sel("year", "Year", ["ALL"] + [str(y) for y in years]),
        sel("region", "Admin Region", ["ALL"] + regions),
        {"name": "qc_only", "type": "bool", "label": "QC-pass only", "default": True},
        {"name": "sample_ids", "type": "text", "label": "Sample IDs",
         "default": "ALL", "hint": "ALL or comma-separated sample IDs"},
    ]


def variant_filter_fields(*, variant_type="SNP", biallelic_only=True, min_maf=0.01,
                          max_missing=0.1, max_sample_missing=0.1, n_snps=2000,
                          ld_prune=False, ld_window=100, ld_step=20, ld_r2=0.1):
    """Shared variant-filter fields — one unified PLINK2 filter for every analysis.

    Every genotype-based analysis (PCA, allele-freq heatmap, Fst, diversity,
    selection scans, haplotype network, ...) embeds this same group AND runs it
    through the same engine: MAF / missingness / sample-missingness / LD pruning
    are all applied by **PLINK2** (``--maf`` / ``--geno`` / ``--mind`` /
    ``--indep-pairwise``). Per-workflow defaults can be overridden via kwargs;
    the field set and the engine never change.
    """
    return [
        {"name": "variant_type", "type": "select", "label": "Variant type",
         "options": ["SNP", "indel", "both"], "default": variant_type,
         "hint": "SNP = drop indels (recommended). Pre-filter on the Pf8 site "
                 "annotations before the PLINK2 step."},
        {"name": "biallelic_only", "type": "bool", "label": "Biallelic only",
         "default": biallelic_only,
         "hint": "Keep sites with exactly one ALT allele (PLINK2 --max-alleles 2)."},
        {"name": "min_maf", "type": "float", "label": "Min MAF", "default": min_maf,
         "min": 0.0, "max": 0.5, "step": 0.01,
         "hint": "Minimum minor allele frequency (PLINK2 --maf). 0 = off."},
        {"name": "max_missing", "type": "float", "label": "Max variant missing",
         "default": max_missing, "min": 0.0, "max": 1.0, "step": 0.05,
         "hint": "Drop sites above this missing-genotype fraction (PLINK2 --geno). "
                 "1 = off."},
        {"name": "max_sample_missing", "type": "float", "label": "Max sample missing",
         "default": max_sample_missing, "min": 0.0, "max": 1.0, "step": 0.05,
         "hint": "Drop samples above this missing fraction (PLINK2 --mind). 1 = off."},
        {"name": "n_snps", "type": "int", "label": "Max SNPs (thinning; 0 = all)",
         "default": n_snps, "min": 0, "max": 200000,
         "hint": "Evenly thin to at most this many SNPs before the PLINK2 step "
                 "(keeps the request synchronous). 0 = no thinning."},
        {"name": "ld_prune", "type": "bool", "label": "LD prune", "default": ld_prune,
         "hint": "Keep approximately unlinked SNPs (PLINK2 --indep-pairwise "
                 "window step r²)."},
        {"name": "ld_window", "type": "int", "label": "LD window (SNPs)",
         "default": ld_window, "min": 2, "step": 10,
         "hint": "PLINK2 --indep-pairwise window size, in variant count."},
        {"name": "ld_step", "type": "int", "label": "LD step (SNPs)",
         "default": ld_step, "min": 1, "step": 5,
         "hint": "PLINK2 --indep-pairwise step (variants to shift the window)."},
        {"name": "ld_r2", "type": "float", "label": "LD r²", "default": ld_r2,
         "min": 0.01, "max": 0.99, "step": 0.05,
         "hint": "PLINK2 --indep-pairwise r² threshold; pairs above this are pruned."},
    ]


# ----------------------------------------------------------------------------
# Sample resolution -> boolean mask aligned to df_meta row order.
# ----------------------------------------------------------------------------
def resolve_samples_mask(
    sample_ids: str = "ALL",
    country: str = "ALL",
    qc_only: bool = True,
    year: str = "ALL",
    region: str = "ALL",
    population: str = "ALL",
) -> tuple[np.ndarray, list[str]]:
    """Return ``(mask, ids)`` where ``mask`` is a boolean array positionally
    aligned to ``sample_metadata()`` rows (the indexing used by the precomputed
    distance matrix), and ``ids`` is the corresponding list of Sample IDs.

    Mirrors the filter logic of ``app.resolve_target_samples`` so the two stay
    in lockstep.
    """
    df = ctx()["df_meta"]
    mask = np.ones(len(df), dtype=bool)

    if qc_only and "QC pass" in df.columns:
        mask &= (df["QC pass"] == True).values  # noqa: E712 (pandas bool col)
    if country and country != "ALL" and "Country" in df.columns:
        mask &= (df["Country"] == country).values
    if population and population != "ALL" and "Population" in df.columns:
        mask &= (df["Population"] == population).values
    if region and region != "ALL" and "Admin level 1" in df.columns:
        mask &= (df["Admin level 1"] == region).values
    if year and str(year) != "ALL" and "Year" in df.columns:
        try:
            mask &= (df["Year"] == int(year)).values
        except Exception:
            pass  # malformed year -> ignore the year filter
    if sample_ids and str(sample_ids).strip().upper() != "ALL":
        wanted = {s.strip() for s in str(sample_ids).split(",") if s.strip()}
        mask &= df["Sample"].isin(wanted).values

    ids = df.loc[mask, "Sample"].tolist()
    if not ids:
        raise ValueError(
            "No samples match those filters (check the Year/Region/Population "
            "combination)."
        )
    return mask, ids


# ----------------------------------------------------------------------------
# Synchronous size guard for genome-wide O(n^2)/O(n^3) analyses.
# ----------------------------------------------------------------------------
def guard_subset_size(n: int, max_n: int, what: str = "this analysis") -> None:
    """Raise ``ValueError`` (-> HTTP 422) when the selected subset is too large
    to run inside a synchronous request."""
    if n > max_n:
        raise ValueError(
            f"Selected {n:,} samples exceeds the synchronous limit of "
            f"{max_n:,} for {what}. Narrow the filters (population / country / "
            f"region). The full QC-pass set (~24,409) runs in tens of minutes "
            f"and is not supported synchronously."
        )


# ----------------------------------------------------------------------------
# Cached cloud artifacts: the precomputed distance matrix and the Fws table.
# ----------------------------------------------------------------------------
_matrix: dict[str, Any] = {}
_fws: dict[str, Any] = {}


def load_distance_matrix() -> np.ndarray:
    """Memory-map the cached 4.44 GB Pf8 mean-genotype distance matrix (once).

    Rows/cols are positionally aligned to ``sample_metadata()`` order, so a mask
    from :func:`resolve_samples_mask` subsets it directly.
    """
    if "M" not in _matrix:
        if not DISTANCE_MATRIX_PATH.exists():
            raise ValueError(
                f"Distance matrix not cached at {DISTANCE_MATRIX_PATH}. Download "
                "Pf8_mean_genotype_distance.npy into the cache/ directory first."
            )
        _matrix["M"] = np.load(DISTANCE_MATRIX_PATH, mmap_mode="r")
    return _matrix["M"]


def subset_distance_matrix(mask: np.ndarray) -> np.ndarray:
    """Return a float32 n×n sub-matrix (diagonal zeroed) for the masked samples."""
    matrix = load_distance_matrix()
    df = ctx()["df_meta"]
    if matrix.shape[0] != len(df):
        raise ValueError(
            f"distance matrix rows ({matrix.shape[0]}) != metadata rows "
            f"({len(df)}); ordering mismatch."
        )
    sub = np.asarray(matrix[mask][:, mask], dtype=np.float32)
    np.fill_diagonal(sub, 0.0)
    return sub


def load_fws_table() -> pd.DataFrame:
    """Load the sample-level Fws table (download-once into the cache)."""
    if "df" not in _fws:
        if not FWS_PATH.exists():
            CACHE_DIR.mkdir(exist_ok=True)
            urllib.request.urlretrieve(FWS_URL, FWS_PATH)
        _fws["df"] = pd.read_csv(FWS_PATH, sep="\t")
    return _fws["df"]


# ----------------------------------------------------------------------------
# PLINK2 subprocess helper (the binary lives in the pf8_api env, on PATH).
# ----------------------------------------------------------------------------
def find_plink2() -> str:
    """Locate the plink2 executable (PATH, then the active env's bin)."""
    exe = shutil.which("plink2")
    if exe:
        return exe
    candidate = os.path.join(sys.prefix, "bin", "plink2")
    if os.path.exists(candidate):
        return candidate
    raise ValueError("plink2 executable not found on PATH or in the active env.")


def region_sample_group(default_locus: str = "Pf3D7_07_v3:403500-406400") -> dict[str, Any]:
    """Shared 'Region' schema group for genotype-based workflows (samples are
    chosen in the shared Samples filter block — incl. the Sample IDs field)."""
    return {"title": "Region", "fields": [
        {"name": "locus", "type": "text", "label": "Region / gene / contig",
         "default": default_locus,
         "hint": "Contig (e.g. Pf3D7_07_v3), gene name/ID, or chrom:start-end"},
    ]}


def parse_id_list(text: str) -> list[str]:
    """Parse sample IDs from pasted text or an uploaded CSV/TXT blob."""
    if not text:
        return []
    out: list[str] = []
    for token in str(text).replace("\t", ",").replace("\n", ",").replace(" ", ",").split(","):
        tok = token.strip().strip('"').strip("'")
        if tok and tok.lower() not in {"sample", "sample_id", "id", "samples"}:
            out.append(tok)
    return out


# Cache of the 1D variant index arrays (chrom/pos/attrs) for the full callset, so
# repeated genotype workflows don't reload ~12.5M-element arrays every request.
_vindex: dict[str, Any] = {}


def _variant_index() -> dict[str, Any]:
    if "vpos" not in _vindex:
        ds = get_pf8().variant_calls()
        _vindex["vchrom"] = np.asarray(ds["variant_chrom"].values)
        _vindex["vpos"] = np.asarray(ds["variant_position"].values)
        _vindex["is_snp"] = (np.asarray(ds["variant_is_snp"].values)
                             if "variant_is_snp" in ds else None)
        _vindex["numalt"] = (np.asarray(ds["variant_numalt"].values)
                             if "variant_numalt" in ds else None)
        _vindex["filter_pass"] = (np.asarray(ds["variant_filter_pass"].values)
                                  if "variant_filter_pass" in ds else None)
        _vindex["sample_id"] = np.asarray(ds["sample_id"].values)
    return _vindex


def load_genotypes_for_analysis(inputs: dict[str, Any], *, max_samples: int | None = None,
                                min_samples: int = 2):
    """Resolve region + samples, apply the shared variant filters, and load genotypes.

    Returns a dict with a scikit-allel ``GenotypeArray`` ``g`` (variants × samples
    × 2), ``positions``, ``chrom``, kept ``names`` and their ``pops``. Used by all
    genotype-based analysis workflows (freq heatmap, Fst, diversity, scans, ...).
    The MAF / missingness / LD filtering is delegated to PLINK2 via
    :func:`plink2_filter_genotypes`, so every workflow filters identically.
    """
    pf8 = get_pf8()
    df_meta = ctx()["df_meta"]
    smart = ctx()["smart_parse_region"]
    resolve = ctx()["resolve_target_samples"]

    # --- samples (shared filters + pasted IDs + uploaded CSV) ---
    text = str(inputs.get("sample_ids", "ALL") or "ALL")
    csv_ids = parse_id_list(str(inputs.get("ids_csv", "") or ""))
    if csv_ids:
        base = [] if text.strip().upper() == "ALL" else parse_id_list(text)
        effective = ",".join(base + csv_ids) if (base or csv_ids) else "ALL"
    else:
        effective = text
    ids = resolve(effective, inputs.get("country", "ALL"), bool(inputs.get("qc_only", True)),
                  inputs.get("year", "ALL"), inputs.get("region", "ALL"),
                  inputs.get("population", "ALL"))

    # --- region ---
    locus = str(inputs.get("locus", "") or "").strip()
    if not locus:
        raise ValueError("A region / gene / contig is required.")
    contigs = list(getattr(pf8, "contigs", []))
    if locus in contigs:
        chrom, start, end = locus, None, None
    else:
        _, chrom, start, end = smart(locus)

    vi = _variant_index()
    vmask = vi["vchrom"] == chrom
    if start is not None:
        vmask &= (vi["vpos"] >= start) & (vi["vpos"] <= end)
    vtype = inputs.get("variant_type", "SNP")
    if vi["is_snp"] is not None and vtype in ("SNP", "indel"):
        vmask &= vi["is_snp"] if vtype == "SNP" else ~vi["is_snp"]
    if vi["filter_pass"] is not None:
        vmask &= vi["filter_pass"]            # analyses use PASS sites
    if bool(inputs.get("biallelic_only", True)) and vi["numalt"] is not None:
        vmask &= vi["numalt"] == 1
    var_idx = np.flatnonzero(vmask)
    if var_idx.size == 0:
        raise ValueError("No variants pass the region/type filters. Widen the region "
                         "or relax the filters.")
    n_snps = int(inputs.get("n_snps", 0) or 0)
    if n_snps and var_idx.size > n_snps:
        var_idx = var_idx[np.unique(np.linspace(0, var_idx.size - 1, n_snps).astype(int))]

    # --- samples -> dataset columns ---
    pos_idx = pd.Index(vi["sample_id"]).get_indexer(ids)
    keep = pos_idx >= 0
    sample_idx = pos_idx[keep].tolist()
    names = [s for s, k in zip(ids, keep) if k]
    if max_samples and len(sample_idx) > max_samples:
        raise ValueError(f"Selected {len(sample_idx):,} samples exceeds the limit of "
                         f"{max_samples:,} for this analysis. Narrow the filters.")
    if len(sample_idx) < min_samples:
        raise ValueError(f"Need at least {min_samples} samples present in the callset.")

    # Guard against accidentally huge loads (whole chromosome x all samples).
    cells = int(var_idx.size) * len(sample_idx)
    cell_cap = 120_000_000
    if cells > cell_cap:
        raise ValueError(
            f"This request would load {cells:,} genotype cells "
            f"({var_idx.size:,} variants × {len(sample_idx):,} samples), above the "
            f"{cell_cap:,} limit. Reduce 'Max SNPs' (thinning), narrow the region, "
            f"or select fewer samples (e.g. a single population)."
        )

    # --- load genotypes for the thinned variants x selected samples ---
    ds = pf8.variant_calls()
    positions = vi["vpos"][var_idx]
    ref = ds["variant_allele"][var_idx, 0].values
    alts = ds["variant_allele"][var_idx, 1:4].values
    gt = ds["call_genotype"][var_idx][:, sample_idx, :].values

    # --- unified PLINK2 genotype filter (MAF / geno / mind / LD pruning) ---
    # The exact same engine and flags every analysis uses, so results are
    # consistent with the variant_filter_fields() text.
    g, positions, names = plink2_filter_genotypes(
        chrom=chrom, positions=positions, ref=ref, alts=alts, gt=gt, names=names,
        min_maf=float(inputs.get("min_maf", 0.01) or 0.0),
        max_missing=float(inputs.get("max_missing", 0.1) or 1.0),
        max_sample_missing=float(inputs.get("max_sample_missing", 0.1) or 1.0),
        ld_prune=bool(inputs.get("ld_prune", False)),
        ld_window=max(int(inputs.get("ld_window", 100) or 100), 2),
        ld_step=max(int(inputs.get("ld_step", 20) or 20), 1),
        ld_r2=float(inputs.get("ld_r2", 0.1) or 0.1),
    )

    if g.shape[0] == 0 or g.shape[1] < min_samples:
        raise ValueError("No variants/samples remain after filtering. Relax the "
                         "filters or widen the region.")

    pmap = df_meta.set_index("Sample")["Population"]
    pops = [str(pmap.get(n, "NA")) for n in names]
    region = chrom if start is None else f"{chrom}:{start}-{end}"
    return {"g": g, "positions": positions, "chrom": chrom, "region": region,
            "names": names, "pops": pops,
            "n_variants": int(g.shape[0]), "n_samples": int(g.shape[1])}


def run_plink2(args: list[str], cwd: str, timeout: int = 600) -> str:
    """Run plink2 with ``args`` in ``cwd``; raise ValueError on failure."""
    exe = find_plink2()
    proc = subprocess.run(
        [exe, *args], cwd=cwd, capture_output=True, text=True, timeout=timeout
    )
    if proc.returncode != 0:
        tail = (proc.stderr or proc.stdout or "").strip()[-600:]
        raise ValueError(f"plink2 failed ({' '.join(args)}):\n{tail}")
    return proc.stdout


def write_minimal_vcf(path, chrom, positions, ref, alts, gt, names, ids=None) -> None:
    """Write a minimal diploid-GT VCF for a thinned variants × samples block.

    Shared by every PLINK2-backed path so the on-disk encoding is identical.
    ``alts`` is the (n_var, up-to-3) ALT-allele matrix; ``gt`` is (n_var, n_samp, 2)
    allele indices (-1 = missing). ``ids`` optionally sets the VCF ID column per
    variant (e.g. unique tokens to map PLINK2 survivors back to a mask); when
    None the ID column is '.'."""
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##contig=<ID={chrom}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                 + "\t".join(names) + "\n")
        for i in range(len(positions)):
            alt_list = [a for a in alts[i] if a]
            alt_field = ",".join(alt_list) if alt_list else "."
            vid = ids[i] if ids is not None else "."
            cells = []
            for j in range(len(names)):
                a1, a2 = gt[i, j]
                cells.append(f"{'.' if a1 < 0 else a1}/{'.' if a2 < 0 else a2}")
            fh.write(
                f"{chrom}\t{int(positions[i])}\t{vid}\t{ref[i] or 'N'}\t"
                f"{alt_field}\t.\tPASS\t.\tGT\t" + "\t".join(cells) + "\n"
            )


def plink2_filter_genotypes(*, chrom, positions, ref, alts, gt, names,
                            min_maf, max_missing, max_sample_missing,
                            ld_prune, ld_window, ld_step, ld_r2):
    """The single, unified genotype filter for every analysis: PLINK2.

    Applies ``--maf`` / ``--geno`` / ``--mind`` and, when ``ld_prune``,
    ``--indep-pairwise`` LD pruning, then re-exports a VCF and reads the
    survivors back. Returns ``(GenotypeArray, positions, names)`` aligned to the
    retained variants and samples (``--mind`` may drop samples).

    Centralising this guarantees every workflow filters identically — same flags,
    same engine, same results — matching the variant_filter_fields() text.
    """
    import allel

    workdir = tempfile.mkdtemp(prefix="plinkflt_")
    try:
        write_minimal_vcf(Path(workdir) / "in.vcf", chrom, positions, ref, alts,
                          gt, names)
        common_args = ["--vcf", "in.vcf", "--allow-extra-chr",
                       "--set-all-var-ids", "@:#", "--max-alleles", "2"]
        base = list(common_args)
        if min_maf > 0:
            base += ["--maf", str(min_maf)]
        if max_missing < 1:
            base += ["--geno", str(max_missing)]
        if max_sample_missing < 1:
            base += ["--mind", str(max_sample_missing)]

        export = list(common_args)
        if ld_prune:
            # PLINK2 refuses to estimate LD from < 50 samples (unreliable r²).
            # Surface a clear message instead of plink2's raw error.
            if len(names) < 50:
                raise ValueError(
                    f"LD pruning (PLINK2 --indep-pairwise) needs ≥ 50 samples to "
                    f"estimate r², but only {len(names)} are selected. Widen the "
                    f"sample filters or turn LD prune off."
                )
            run_plink2(base + ["--indep-pairwise", str(ld_window), str(ld_step),
                               str(ld_r2), "--out", "prune"], cwd=workdir)
            prune_in = Path(workdir) / "prune.prune.in"
            if not prune_in.exists() or prune_in.stat().st_size == 0:
                raise ValueError("LD pruning removed all variants. Relax the LD r² "
                                 "/ MAF filters or widen the region.")
            export += ["--extract", "prune.prune.in"]
            if max_missing < 1:
                export += ["--geno", str(max_missing)]
            if max_sample_missing < 1:
                export += ["--mind", str(max_sample_missing)]
        else:
            export = list(base)
        export += ["--export", "vcf", "--out", "filtered"]
        run_plink2(export, cwd=workdir)

        out_vcf = Path(workdir) / "filtered.vcf"
        if not out_vcf.exists():
            raise ValueError("No variants or samples remain after the PLINK2 "
                             "filters. Relax the filters or widen the region.")
        cb = allel.read_vcf(str(out_vcf),
                            fields=["calldata/GT", "variants/POS", "samples"])
        if (not cb) or ("calldata/GT" not in cb) or cb["calldata/GT"].shape[0] == 0:
            raise ValueError("No variants remain after the PLINK2 filters. Relax "
                             "the filters or widen the region.")
        g = allel.GenotypeArray(cb["calldata/GT"])
        pos = np.asarray(cb["variants/POS"])
        surv_names = [str(s) for s in cb["samples"]]
        return g, pos, surv_names
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
