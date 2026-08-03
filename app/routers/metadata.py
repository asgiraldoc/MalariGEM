"""Metadata & discovery endpoints."""
from __future__ import annotations

from fastapi import APIRouter, Query, Response

from app import data
from app.services import filters

router = APIRouter(tags=["Metadata"])


@router.get("/api/v1/metadata")
def get_metadata(
    country: str = Query("ALL", description="Country filter; comma-separated for multiple"),
    population: str = Query("ALL", description="Population filter; comma-separated for multiple"),
    year: str = Query("ALL", description="Year filter; comma-separated for multiple"),
    qc_only: bool = Query(True, description="QC-pass samples only"),
    limit: int = Query(100, ge=1, le=5000, description="Max rows returned"),
    offset: int = Query(0, ge=0, description="Pagination offset"),
    fields: str = Query(None, description="Comma-separated column names to include"),
):
    """Sample metadata as JSON with multi-valued filtering, QC gating, paging."""
    df = filters.filter_metadata_df(country, population, year, qc_only)
    total = len(df)
    df = df.iloc[offset:offset + limit]
    if fields:
        cols = [c.strip() for c in fields.split(",") if c.strip() in df.columns]
        if cols:
            df = df[cols]
    return {
        "total": total,
        "offset": offset,
        "limit": limit,
        "data": df.fillna("").to_dict(orient="records"),
    }


@router.get("/api/v1/metadata/export", response_class=Response)
def export_metadata(
    country: str = Query("ALL", description="Country filter; comma-separated for multiple"),
    population: str = Query("ALL", description="Population filter; comma-separated for multiple"),
    year: str = Query("ALL", description="Year filter; comma-separated for multiple"),
    qc_only: bool = Query(True, description="QC-pass samples only"),
    fields: str = Query(None, description="Comma-separated columns (default: rich sample set)"),
):
    """Download ALL matching samples as CSV (no pagination)."""
    df = filters.filter_metadata_df(country, population, year, qc_only)
    if fields:
        cols = [c.strip() for c in fields.split(",") if c.strip() in df.columns]
    else:
        default = ["Sample", "Country", "Admin level 1", "Population", "Year",
                   "Study", "QC pass", "Sample was in Pf7"]
        cols = [c for c in default if c in df.columns]
    if cols:
        df = df[cols]
    csv = df.fillna("").to_csv(index=False)
    return Response(
        content=csv, media_type="text/csv",
        headers={"Content-Disposition": "attachment; filename=Pf8_samples.csv"},
    )


@router.get("/api/v1/metadata/summary")
def metadata_summary():
    """Aggregate statistics for the metadata dashboard."""
    return {
        "total_samples": data.TOTAL_SAMPLES,
        "qc_pass": data.QC_PASS_COUNT,
        "qc_fail": data.QC_FAIL_COUNT,
        "countries": data.COUNTRY_COUNTS,
        "populations": data.POPULATION_COUNTS,
        "studies": data.STUDY_COUNTS,
        "years": data.YEAR_COUNTS,
        "pf7_overlap": data.PF7_OVERLAP,
        "contigs": data.CONTIGS,
        "regions": data.AVAILABLE_REGIONS,
        "metadata_fields": data.META_COLUMNS,
    }


@router.get("/api/v1/countries")
def list_countries():
    """List all countries with sample counts."""
    return {"countries": data.COUNTRY_COUNTS}


@router.get("/api/v1/populations")
def list_populations():
    """List all populations with sample counts."""
    return {"populations": data.POPULATION_COUNTS}


@router.get("/api/v1/contigs")
def list_contigs():
    """List reference genome contigs (chromosomes)."""
    return {"contigs": data.CONTIGS}


@router.get("/api/v1/regions")
def list_regions():
    """List admin level 1 regions present in the metadata."""
    return {"regions": data.AVAILABLE_REGIONS}
