"""Gene search & resolution endpoints."""
from __future__ import annotations

from fastapi import APIRouter, HTTPException, Query

from app import data
from app.services import regions

router = APIRouter(tags=["Genes"])


@router.get("/api/v1/genes/search")
def search_genes(
    q: str = Query(..., min_length=2, description="Gene name or partial ID"),
    limit: int = Query(20, ge=1, le=100),
):
    """Fuzzy gene search against the Pf8 annotation database."""
    q_upper = q.strip().upper()
    results = []
    for name, gid in data.GENE_NAME_MAP.items():
        if q_upper in name or q_upper in gid.upper():
            results.append({"name": name, "id": gid})
        if len(results) >= limit:
            break
    return {"query": q, "results": results}


@router.get("/api/v1/genes/{gene_id}")
def gene_detail(gene_id: str):
    """Resolve a Gene ID or common name and return its genomic coordinates."""
    try:
        _, chrom, start, end = regions.smart_parse_region(gene_id)
        return {
            "input": gene_id,
            "chrom": chrom,
            "start": start,
            "end": end,
            "length_bp": end - start,
            "region_string": f"{chrom}:{start}-{end}",
        }
    except HTTPException:
        raise
    except ValueError as e:
        raise HTTPException(status_code=404, detail=str(e))
