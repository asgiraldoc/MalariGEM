"""
Pf8 Genome Browser — PLINK2 quality-filter pipeline + IGV.js track serving.

Endpoints
---------
GET  /api/v1/browser/status          — check if static files are ready
POST /api/v1/browser/prepare         — run PLINK2 pipeline for a region/population
GET  /api/v1/browser/tracks/{fname}  — serve FASTA / GFF3 / VCF cache files
"""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd
from fastapi import APIRouter, HTTPException, Query
from fastapi.responses import FileResponse

# ---------------------------------------------------------------------------
BROWSER_CACHE = Path(__file__).resolve().parent.parent / "cache" / "browser"
FASTA_PATH    = BROWSER_CACHE / "Pf3D7_v3.fasta"
FASTA_FAI     = BROWSER_CACHE / "Pf3D7_v3.fasta.fai"
GFF3_PATH     = BROWSER_CACHE / "Pf3D7_v3_genes.gff3.gz"
GFF3_TBI      = BROWSER_CACHE / "Pf3D7_v3_genes.gff3.gz.tbi"

# When population=ALL, subsample this many samples for MAF/missing calculation.
MAX_SAMPLES_PLINK = 1_000
# Thin to this many variants before loading genotypes (reduces zarr load).
MAX_VARIANTS_CAP  = 10_000

_ctx: dict[str, Any] = {}
_static_ready: dict[str, bool] = {"fasta": False, "gff3": False}

router = APIRouter(prefix="/api/v1/browser", tags=["Genome Browser"])


# ---------------------------------------------------------------------------
# Context injection (called once at startup by app.py)
# ---------------------------------------------------------------------------

def init_context(*, get_pf8: Callable, df_meta: pd.DataFrame,
                 variant_index_fn: Callable,
                 smart_parse_region: Callable) -> None:
    """Wire in app.py's live objects. variant_index_fn = analysis.common._variant_index.

    ``get_pf8`` resolves the Pf8 client for the current request's data source
    (local/cloud); call it fresh per request instead of caching the client."""
    _ctx["get_pf8"] = get_pf8
    _ctx["df"]     = df_meta
    _ctx["vi_fn"]  = variant_index_fn
    _ctx["parse"]  = smart_parse_region
    BROWSER_CACHE.mkdir(parents=True, exist_ok=True)
    # Mark ready if files already exist from a previous run.
    _static_ready["fasta"] = FASTA_PATH.exists() and FASTA_FAI.exists()
    _static_ready["gff3"]  = GFF3_PATH.exists() and GFF3_TBI.exists()


# ---------------------------------------------------------------------------
# CLI tool helpers
# ---------------------------------------------------------------------------

def _find(name: str) -> str:
    exe = shutil.which(name)
    if exe:
        return exe
    candidate = Path(sys.prefix) / "bin" / name
    if candidate.exists():
        return str(candidate)
    raise RuntimeError(f"'{name}' not found on PATH or in active env")


# ---------------------------------------------------------------------------
# One-time static file generation (called from a background thread at startup)
# ---------------------------------------------------------------------------

def _ensure_reference_fasta() -> None:
    if FASTA_PATH.exists() and FASTA_FAI.exists():
        _static_ready["fasta"] = True
        return
    pf8  = _ctx["get_pf8"]()
    LINE = 60
    fai_rows: list[str] = []
    offset = 0
    print("▶ browser: generating reference FASTA…", flush=True)
    with open(FASTA_PATH, "wb") as f:
        for contig in pf8.contigs:
            seq_arr = pf8.genome_sequence(region=contig).compute()
            seq     = b"".join(seq_arr).decode("ascii").upper()
            length  = len(seq)
            header  = f">{contig}\n".encode()
            f.write(header)
            seq_start = offset + len(header)
            body = ("\n".join(seq[i:i+LINE] for i in range(0, length, LINE)) + "\n").encode()
            f.write(body)
            # fai format: NAME  LENGTH  OFFSET  LINEBASES  LINEWIDTH(\n)
            fai_rows.append(f"{contig}\t{length}\t{seq_start}\t{LINE}\t{LINE + 1}")
            offset += len(header) + len(body)
    with open(FASTA_FAI, "w") as f:
        f.write("\n".join(fai_rows) + "\n")
    _static_ready["fasta"] = True
    print(f"✓ browser: FASTA ready ({FASTA_PATH.stat().st_size / 1e6:.1f} MB)", flush=True)


def _ensure_gene_gff3() -> None:
    if GFF3_PATH.exists() and GFF3_TBI.exists():
        _static_ready["gff3"] = True
        return
    pf8 = _ctx["get_pf8"]()
    print("▶ browser: generating gene GFF3…", flush=True)
    df  = pf8.genome_features(attributes=["ID", "Name", "description", "Parent"])

    raw = BROWSER_CACHE / "_genes_raw.gff3"
    with open(raw, "w") as f:
        for _, row in df.iterrows():
            attrs = []
            for k in ("ID", "Name", "Parent", "description"):
                v = row.get(k)
                if pd.notna(v) and str(v).strip() not in ("", "nan", "None"):
                    attrs.append(f"{k}={str(v).replace(';','%3B').replace(',','%2C')}")
            score = "." if pd.isna(row.get("score")) else str(row["score"])
            phase = "." if pd.isna(row.get("phase")) else str(int(row["phase"]))
            f.write("\t".join([
                str(row["contig"]), str(row["source"]), str(row["type"]),
                str(int(row["start"])), str(int(row["end"])),
                score, str(row["strand"]), phase,
                ";".join(attrs) or ".",
            ]) + "\n")

    # Sort by contig (lexicographic) then start position (numeric)
    r = subprocess.run(
        ["sort", "-k1,1", "-k4,4n", "--stable", str(raw)],
        capture_output=True, text=True, timeout=120
    )
    if r.returncode != 0:
        raise RuntimeError(f"sort failed: {r.stderr}")

    sorted_gff = BROWSER_CACHE / "_genes_sorted.gff3"
    with open(sorted_gff, "w") as f:
        f.write("##gff-version 3\n")
        f.write(r.stdout)

    bgzip = _find("bgzip")
    tabix = _find("tabix")
    with open(GFF3_PATH, "wb") as gz:
        rb = subprocess.run([bgzip, "-c", str(sorted_gff)],
                            stdout=gz, stderr=subprocess.PIPE, timeout=120)
        if rb.returncode != 0:
            raise RuntimeError(f"bgzip failed: {rb.stderr.decode()}")
    rt = subprocess.run([tabix, "-p", "gff", str(GFF3_PATH)],
                        capture_output=True, text=True, timeout=120)
    if rt.returncode != 0:
        raise RuntimeError(f"tabix failed: {rt.stderr}")

    raw.unlink(missing_ok=True)
    sorted_gff.unlink(missing_ok=True)
    _static_ready["gff3"] = True
    print(f"✓ browser: GFF3 ready ({GFF3_PATH.stat().st_size / 1e3:.0f} kB)", flush=True)


def ensure_static_files() -> None:
    """Generate reference FASTA + gene GFF3 (intended for a background thread)."""
    for fn, label in [(_ensure_reference_fasta, "FASTA"), (_ensure_gene_gff3, "GFF3")]:
        try:
            fn()
        except Exception as exc:  # noqa: BLE001
            print(f"⚠ browser: {label} generation failed — {exc}", flush=True)


# ---------------------------------------------------------------------------
# VCF writing: (V, S, 2) int8 genotypes → text VCF
# ---------------------------------------------------------------------------

# Lookup for biallelic genotypes: allele value offset by +1 to avoid negative indices.
# a0/a1 in {-1=missing, 0=ref, 1=alt} → index with +1 → {0, 1, 2}
_GT_LOOKUP = np.array([
    ["./.", "./.", "./."],   # a0 = -1 (missing)
    ["./.", "0/0", "0/1"],   # a0 =  0
    ["./.", "1/0", "1/1"],   # a0 =  1
], dtype=object)


def _write_vcf(path: Path, chrom: str, positions: np.ndarray,
               alleles: np.ndarray, genotypes: np.ndarray,
               sample_ids: list[str]) -> None:
    """Write a minimal VCF (GT only). genotypes: (V, S, 2) int8, alleles: (V, ≥2) object."""
    n_var = genotypes.shape[0]
    # Vectorised GT encoding via lookup (biallelic: a0/a1 ∈ {-1, 0, 1})
    a0 = np.clip(genotypes[:, :, 0].astype(int) + 1, 0, 2)   # (V, S)
    a1 = np.clip(genotypes[:, :, 1].astype(int) + 1, 0, 2)   # (V, S)
    gt_mat = _GT_LOOKUP[a0, a1]                                # (V, S) object strings

    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("\t".join(
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
            + sample_ids
        ) + "\n")
        for i in range(n_var):
            ref  = str(alleles[i, 0]) if alleles[i, 0] is not None else "N"
            alts = [str(a) for a in alleles[i, 1:]
                    if a is not None and str(a) not in ("", "nan", "None")]
            alt  = ",".join(alts) or "."
            row  = [chrom, str(int(positions[i])), ".", ref, alt,
                    ".", "PASS", ".", "GT"] + gt_mat[i].tolist()
            f.write("\t".join(row) + "\n")


# ---------------------------------------------------------------------------
# Cache key
# ---------------------------------------------------------------------------

def _cache_key(chrom: str, start, end, population: str, sample_ids: str,
               min_maf: float, max_missing: float,
               qc_only: bool, max_variants: int, ld_prune: bool = False,
               ld_window: int = 100, ld_step: int = 20,
               ld_r2: float = 0.1) -> str:
    h = hashlib.md5(json.dumps({
        "c": chrom, "s": start, "e": end, "p": population,
        "ids": sample_ids.strip().upper(),
        "maf": round(min_maf, 6), "miss": round(max_missing, 4),
        "qc": qc_only, "maxv": max_variants,
        "ldp": ld_prune, "ldw": ld_window, "lds": ld_step, "ldr": round(ld_r2, 4),
    }, sort_keys=True).encode()).hexdigest()[:12]
    return f"variants_{chrom}_{h}.vcf.gz"


# ---------------------------------------------------------------------------
# Main pipeline: zarr → scikit-allel pre-filter → PLINK2 → VCF.gz + .tbi
# ---------------------------------------------------------------------------

def _prepare_vcf(chrom: str, start, end, population: str, sample_ids: str,
                 min_maf: float, max_missing: float,
                 max_variants: int, qc_only: bool, ld_prune: bool = False,
                 ld_window: int = 100, ld_step: int = 20,
                 ld_r2: float = 0.1) -> dict[str, Any]:
    import allel

    pf8 = _ctx["get_pf8"]()
    df  = _ctx["df"]
    vi  = _ctx["vi_fn"]()  # shared cached index from analysis.common
    t0  = time.time()

    # ── variant pre-filter using the cached index ────────────────────────
    vmask = vi["vchrom"] == chrom
    if start is not None:
        vmask &= vi["vpos"] >= start
    if end is not None:
        vmask &= vi["vpos"] <= end
    if vi["filter_pass"] is not None:
        vmask &= vi["filter_pass"]
    if vi["is_snp"] is not None:
        vmask &= vi["is_snp"]
    if vi["numalt"] is not None:
        vmask &= vi["numalt"] == 1   # biallelic only

    var_idx = np.flatnonzero(vmask)
    if var_idx.size == 0:
        raise ValueError(
            "No biallelic PASS SNPs found in that region. "
            "Check that the contig name and coordinates are correct."
        )
    n_region = int(var_idx.size)

    # Thin evenly to max_variants before loading any genotype data.
    if var_idx.size > max_variants:
        thin = np.unique(
            np.round(np.linspace(0, var_idx.size - 1, max_variants)).astype(int)
        )
        var_idx = var_idx[thin]

    # ── sample selection ─────────────────────────────────────────────────
    if sample_ids.strip().upper() != "ALL":
        explicit = [s.strip() for s in sample_ids.split(",") if s.strip()]
        mask = np.isin(df["Sample"].values, explicit)
    else:
        mask = np.ones(len(df), dtype=bool)
        if qc_only and "QC pass" in df.columns:
            mask &= (df["QC pass"] == True).values  # noqa: E712
        if population != "ALL" and "Population" in df.columns:
            mask &= (df["Population"] == population).values
    meta_ids = df["Sample"].values[mask]
    if len(meta_ids) == 0:
        raise ValueError("No samples match those filters.")

    # Subsample when population=ALL to keep genotype load manageable.
    if len(meta_ids) > MAX_SAMPLES_PLINK:
        rng = np.random.default_rng(42)
        meta_ids = rng.choice(meta_ids, MAX_SAMPLES_PLINK, replace=False)

    # Map to zarr column indices (shared sample_id array from the variant index).
    zarr_ids = vi["sample_id"]
    col_map  = {sid: i for i, sid in enumerate(zarr_ids)}
    sample_idx = [col_map[s] for s in meta_ids if s in col_map]
    sel_ids    = [str(s) for s in meta_ids if s in col_map]
    if len(sample_idx) < 5:
        raise ValueError(
            "Fewer than 5 samples found in the callset for those filters."
        )

    cells = int(var_idx.size) * len(sample_idx)
    if cells > 50_000_000:
        raise ValueError(
            f"This would load {cells:,} genotype cells "
            f"({var_idx.size:,} variants × {len(sample_idx):,} samples). "
            "Reduce Max Variants or select a specific population."
        )

    # ── load genotypes + alleles from zarr ──────────────────────────────
    ds     = pf8.variant_calls()
    gt_raw = ds["call_genotype"][var_idx][:, sample_idx, :].values   # (V, S, 2) int8
    al_raw = ds["variant_allele"][var_idx, :].values                  # (V, 7) object
    positions = vi["vpos"][var_idx]

    g = allel.GenotypeArray(gt_raw)

    # ── scikit-allel pre-filter (fast, avoids large intermediate VCFs) ──
    keepv = np.ones(g.shape[0], dtype=bool)
    if max_missing < 1.0:
        keepv &= g.is_missing().mean(axis=1) <= max_missing
    if min_maf > 0:
        ac = g.count_alleles()
        with np.errstate(divide="ignore", invalid="ignore"):
            af = ac.to_frequencies()
        keepv &= (1.0 - np.nanmax(af, axis=1)) >= min_maf
    g         = g.compress(keepv, axis=0)
    positions = positions[keepv]
    al_raw    = al_raw[keepv]

    if g.shape[0] == 0:
        raise ValueError(
            "No variants remain after pre-filtering. Relax MAF or missing thresholds."
        )

    # ── LD pruning (optional, PLINK2 --indep-pairwise) ──────────────────
    # Same engine as the Extraction and Analysis tabs: write a VCF with unique
    # per-variant IDs, let PLINK2 compute the pruned set, then map the surviving
    # IDs back onto g/positions/al_raw.
    if ld_prune and g.shape[0] > 1:
        from analysis import common as _plink
        if g.shape[1] < 50:
            raise ValueError(
                f"LD pruning (PLINK2 --indep-pairwise) needs ≥ 50 samples to "
                f"estimate r², but only {g.shape[1]} are selected. Widen the "
                f"sample filters or turn LD pruning off."
            )
        with tempfile.TemporaryDirectory(prefix="pf8_browser_ld_") as _ld_str:
            _ld = Path(_ld_str)
            _ids = [f"v{i}" for i in range(g.shape[0])]
            _plink.write_minimal_vcf(_ld / "ld.vcf", chrom, positions,
                                     al_raw[:, 0], al_raw[:, 1:4], g.values,
                                     sel_ids, ids=_ids)
            _plink.run_plink2(
                ["--vcf", "ld.vcf", "--allow-extra-chr", "--max-alleles", "2",
                 "--maf", str(min_maf), "--geno", str(max_missing),
                 "--indep-pairwise", str(max(int(ld_window), 2)),
                 str(max(int(ld_step), 1)), str(ld_r2), "--out", "prune"],
                cwd=_ld_str,
            )
            prune_in = _ld / "prune.prune.in"
            keep = np.zeros(g.shape[0], dtype=bool)
            if prune_in.exists() and prune_in.stat().st_size > 0:
                for ln in prune_in.read_text().splitlines():
                    tok = ln.strip()
                    if tok.startswith("v"):
                        try:
                            keep[int(tok[1:])] = True
                        except (ValueError, IndexError):
                            pass
        g         = g.compress(keep, axis=0)
        positions = positions[keep]
        al_raw    = al_raw[keep]
        if g.shape[0] == 0:
            raise ValueError(
                "LD pruning removed all variants. "
                "Relax the r² threshold or increase the window size."
            )

    n_prefilter = int(g.shape[0])

    # ── PLINK2 filter (mandatory, independent of F1-F4 workflows) ───────
    with tempfile.TemporaryDirectory(prefix="pf8_browser_") as tmp_str:
        tmpdir  = Path(tmp_str)
        vcf_in  = tmpdir / "input.vcf"
        out_pfx = str(tmpdir / "filtered")

        _write_vcf(vcf_in, chrom, positions, al_raw, g.values, sel_ids)

        plink2 = _find("plink2")
        cmd = [
            plink2,
            "--vcf", str(vcf_in),
            "--allow-extra-chr",
            "--no-psam-pheno",
            "--maf", str(min_maf),
            "--geno", str(max_missing),
            "--export", "vcf", "id-paste=iid",
            "--out", out_pfx,
        ]

        r = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        if r.returncode != 0:
            tail = (r.stderr or r.stdout or "")[-600:].strip()
            raise ValueError(f"PLINK2 failed:\n{tail}")

        plink_vcf = Path(out_pfx + ".vcf")
        if not plink_vcf.exists():
            raise ValueError("PLINK2 produced no output VCF.")

        with open(plink_vcf) as fh:
            n_plink = sum(1 for ln in fh if not ln.startswith("#"))
        if n_plink == 0:
            raise ValueError(
                "PLINK2 filtered out all variants. "
                "Try relaxing MAF, missing rate, or HWE threshold."
            )

        # bgzip + tabix
        bgzip = _find("bgzip")
        tabix = _find("tabix")
        plink_gz = Path(out_pfx + ".vcf.gz")
        with open(plink_gz, "wb") as gz:
            rb = subprocess.run([bgzip, "-c", str(plink_vcf)],
                                stdout=gz, stderr=subprocess.PIPE, timeout=120)
            if rb.returncode != 0:
                raise RuntimeError(f"bgzip failed: {rb.stderr.decode()}")
        rt = subprocess.run([tabix, "-p", "vcf", str(plink_gz)],
                            capture_output=True, text=True, timeout=60)
        if rt.returncode != 0:
            raise RuntimeError(f"tabix failed: {rt.stderr}")

        fname    = _cache_key(chrom, start, end, population, sample_ids, min_maf, max_missing,
                              qc_only, max_variants,
                              ld_prune, ld_window, ld_step, ld_r2)
        dest_vcf = BROWSER_CACHE / fname
        dest_tbi = Path(str(dest_vcf) + ".tbi")
        shutil.copy2(plink_gz, dest_vcf)
        shutil.copy2(str(plink_gz) + ".tbi", dest_tbi)

    return {
        "vcf_file": fname,
        "n_variants_region":      n_region,
        "n_variants_thinned":     int(var_idx.size),
        "n_variants_prefiltered": n_prefilter,
        "n_variants_plink2":      n_plink,
        "n_samples":              len(sample_idx),
        "elapsed_s":              round(time.time() - t0, 1),
        "cached":                 False,
        "region_resolved": (
            f"{chrom}:{start}-{end}"
            if start is not None and end is not None else chrom
        ),
    }


# ---------------------------------------------------------------------------
# FastAPI routes
# ---------------------------------------------------------------------------

@router.get("/status")
def browser_status():
    """Check whether the static reference and gene annotation files are ready."""
    return {
        "fasta_ready": _static_ready["fasta"],
        "gff3_ready":  _static_ready["gff3"],
    }


@router.post("/prepare")
def prepare_browser(
    region:       str   = Query(..., description="Gene name, PlasmoDB ID, or chrom:start-end"),
    sample_ids:   str   = Query("ALL", description="Comma-separated sample IDs or ALL"),
    population:   str   = Query("ALL", description="Population code or ALL"),
    min_maf:      float = Query(0.01, ge=0.0, le=0.5),
    max_missing:  float = Query(0.10, ge=0.0, le=1.0),
    max_variants: int   = Query(10_000, ge=100, le=100_000,
                                description="Max variants to thin to before loading genotypes"),
    qc_only:      bool  = Query(True),
    ld_prune:     bool  = Query(False),
    ld_window:    int   = Query(100, ge=2),
    ld_step:      int   = Query(20, ge=1),
    ld_r2:        float = Query(0.1, ge=0.01, le=0.99),
):
    """
    Run the PLINK2 quality-filter pipeline for a genomic region.

    Accepts a gene name (CRT, KELCH13), PlasmoDB ID (PF3D7_0709000),
    or explicit coordinates (Pf3D7_07_v3:403221-406317).
    Returns the filename of the cached VCF.gz (and .tbi) track file.
    """
    try:
        _, chrom, start, end = _ctx["parse"](region)
    except HTTPException:
        raise
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(status_code=422,
                            detail=f"Could not parse region '{region}': {exc}")

    key  = _cache_key(chrom, start, end, population, sample_ids, min_maf, max_missing,
                      qc_only, max_variants, ld_prune, ld_window, ld_step, ld_r2)
    dest = BROWSER_CACHE / key
    region_resolved = f"{chrom}:{start}-{end}"
    if dest.exists() and Path(str(dest) + ".tbi").exists():
        return {"vcf_file": key, "cached": True, "region_resolved": region_resolved}
    try:
        return _prepare_vcf(chrom, start, end, population, sample_ids, min_maf, max_missing,
                            max_variants, qc_only,
                            ld_prune, ld_window, ld_step, ld_r2)
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(status_code=500, detail=f"Browser preparation failed: {exc}")


@router.get("/tracks/{filename}")
def serve_track(filename: str):
    """Serve a static browser track file (FASTA, FAI, GFF3.gz, TBI, VCF.gz)."""
    path = BROWSER_CACHE / filename
    if not path.exists():
        raise HTTPException(status_code=404, detail=f"Track file not found: {filename}")
    fn = filename.lower()
    if fn.endswith(".fasta") or fn.endswith(".fa") or fn.endswith(".fai"):
        mime = "text/plain"
    else:
        mime = "application/octet-stream"
    return FileResponse(
        str(path), media_type=mime,
        headers={
            "Access-Control-Allow-Origin": "*",
            "Cache-Control": "public, max-age=86400",
        },
    )
