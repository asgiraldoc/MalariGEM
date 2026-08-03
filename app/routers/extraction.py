"""Extraction endpoints: multi-FASTA and VCF slicing (with gene-list support)."""
from __future__ import annotations

from fastapi import APIRouter, HTTPException, Query, Response

from app.services import extraction, filters

router = APIRouter(tags=["Extraction"])


@router.get("/api/v1/fasta", response_class=Response)
def extract_fasta(
    input_region: str = Query(..., description="Coordinates, Gene ID, or common name. A comma/newline list returns a .zip with one FASTA per gene."),
    sample_ids: str = Query("ALL", description="Comma-separated Sample IDs or 'ALL'"),
    country: str = Query("ALL", description="Country filter or 'ALL'"),
    year: str = Query("ALL", description="Collection year filter or 'ALL'"),
    region: str = Query("ALL", description="Admin level 1 region filter or 'ALL'"),
    population: str = Query("ALL", description="Population filter (e.g. AF-W, SA) or 'ALL'"),
    qc_only: bool = Query(True, description="Restrict to QC-pass samples"),
    gene_part: str = Query("genomic", description="'genomic' (full span) or 'cds' (longest transcript coding sequence). Ignored for raw coordinates."),
    snp_only: bool = Query(False, description="Keep only SNPs (drop indels)"),
    biallelic_only: bool = Query(False, description="Keep only biallelic sites (one ALT allele)"),
    min_maf: float = Query(0.0, ge=0.0, le=0.5, description="Minimum minor allele frequency (0 = off)"),
    max_missing: float = Query(1.0, ge=0.0, le=1.0, description="Maximum missing-genotype fraction (1 = off)"),
    ld_prune: bool = Query(False, description="LD-prune to approximately unlinked SNPs"),
    ld_window: int = Query(100, ge=2, le=100000, description="LD window size (number of SNPs)"),
    ld_step: int = Query(20, ge=1, le=100000, description="LD window step (number of SNPs)"),
    ld_r2: float = Query(0.1, ge=0.01, le=0.99, description="LD r² threshold"),
):
    """**Multi-FASTA Extractor** — reference with observed SNPs injected per sample.

    One gene/region → a plain ``.fasta``; a list → a ``.zip`` with one FASTA per gene.
    """
    try:
        target_list = filters.resolve_target_samples(
            sample_ids, country, qc_only, year, region, population)
        vfilters = dict(
            snp_only=snp_only, biallelic_only=biallelic_only, min_maf=min_maf,
            max_missing=max_missing, ld_prune=ld_prune, ld_window=ld_window,
            ld_step=ld_step, ld_r2=ld_r2,
        )
        return extraction.build_fasta_response(
            input_region, target_list, country=country,
            gene_part=gene_part, filters=vfilters)
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


@router.get("/api/v1/vcf", response_class=Response)
def extract_vcf(
    input_region: str = Query(..., description="Coordinates, Gene ID, or common name. A comma/newline list yields one sorted VCF with all genes concatenated."),
    sample_ids: str = Query("ALL", description="Comma-separated Sample IDs or 'ALL'"),
    country: str = Query("ALL", description="Country filter or 'ALL'"),
    year: str = Query("ALL", description="Collection year filter or 'ALL'"),
    region: str = Query("ALL", description="Admin level 1 region filter or 'ALL'"),
    population: str = Query("ALL", description="Population filter (e.g. AF-W, SA) or 'ALL'"),
    qc_only: bool = Query(True, description="Restrict to QC-pass samples"),
    snp_only: bool = Query(False, description="Keep only SNPs (drop indels)"),
    biallelic_only: bool = Query(False, description="Keep only biallelic sites (one ALT allele)"),
    min_maf: float = Query(0.0, ge=0.0, le=0.5, description="Minimum minor allele frequency (0 = off)"),
    max_missing: float = Query(1.0, ge=0.0, le=1.0, description="Maximum missing-genotype fraction (1 = off)"),
    ld_prune: bool = Query(False, description="LD-prune to approximately unlinked SNPs"),
    ld_window: int = Query(100, ge=2, le=100000, description="LD window size (number of SNPs)"),
    ld_step: int = Query(20, ge=1, le=100000, description="LD window step (number of SNPs)"),
    ld_r2: float = Query(0.1, ge=0.01, le=0.99, description="LD r² threshold"),
):
    """**VCF Slicer** — VCFv4.2 with diploid GT fields for the requested region(s)."""
    try:
        target_list = filters.resolve_target_samples(
            sample_ids, country, qc_only, year, region, population)
        vfilters = dict(
            snp_only=snp_only, biallelic_only=biallelic_only, min_maf=min_maf,
            max_missing=max_missing, ld_prune=ld_prune, ld_window=ld_window,
            ld_step=ld_step, ld_r2=ld_r2,
        )
        return extraction.build_vcf_response(
            input_region, target_list, country=country, filters=vfilters)
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
