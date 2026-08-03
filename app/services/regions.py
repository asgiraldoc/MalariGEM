"""Region/gene resolution and the variant-region slice helper.

Pure logic ported verbatim from the monolith, reading the cached annotation
tables from :mod:`app.data`. Covers:
  - parsing the Region/Gene field (single entry or a list)
  - resolving common names / PlasmoDB IDs / raw coordinates to (chrom, start, end)
  - resolving a gene to the CDS of its longest transcript
  - slicing a variant dataset to a contig range
"""
from __future__ import annotations

from fastapi import HTTPException

from app import data

# Reverse-complement table (IUPAC bases left as-is).
_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    """Reverse-complement a nucleotide string."""
    return seq.translate(_COMPLEMENT)[::-1]


def split_region_list(input_region: str) -> list[str]:
    """Parse the Region/Gene field into a list of individual entries.

    Entries may be separated by comma, semicolon, or newline. A single coordinate
    string like ``Pf3D7_07_v3:403221-406317`` stays intact (we never split on ':'
    or '-'). Returns at least one entry.
    """
    raw = (input_region or "").replace(";", "\n").replace(",", "\n")
    items = [p.strip() for p in raw.splitlines() if p.strip()]
    return items or [input_region.strip()]


def safe_region_name(s: str) -> str:
    """Sanitize a user-typed region/gene into a filesystem-safe token."""
    return s.replace(":", "_").replace("-", "_").replace(" ", "").replace("/", "_")


def smart_parse_region(input_region: str):
    """Resolve coordinates, Gene IDs, or common names using the local cache only.

    Returns ``(region_string, chrom, start, end)``.
    """
    clean = input_region.strip()

    # 1. Direct coordinates.
    if ":" in clean and "-" in clean:
        try:
            chrom, pos_range = clean.split(":")
            start, end = map(int, pos_range.split("-"))
            return clean, chrom, start, end
        except Exception:
            pass

    # 2. Common name (CRT, KELCH13) -> PlasmoDB ID.
    query_id = clean
    if clean.upper() in data.GENE_NAME_MAP:
        query_id = data.GENE_NAME_MAP[clean.upper()]

    # 3. Look up the ID in the annotation table.
    match = data.df_features[data.df_features["ID"] == query_id]
    if match.empty:
        raise HTTPException(
            status_code=404,
            detail=f"Gene or ID '{clean}' not found in Pf8 annotations. "
                   "Try Chromosome:Start-End.",
        )

    row = match.iloc[0]
    chrom = str(row["contig"])
    start = int(row["start"])
    end = int(row["end"])
    return f"{chrom}:{start}-{end}", chrom, start, end


def resolve_cds(input_region: str):
    """Resolve a gene name/ID to the CDS of its *longest* transcript.

    'Longest' = the mRNA whose summed CDS length is greatest. Intervals are the
    CDS segments only (no UTRs/introns), in genomic ascending order; callers
    reverse-complement when ``strand == '-'``. Returns ``None`` for raw
    coordinates or genes without an annotated protein-coding CDS.
    """
    clean = input_region.strip()

    # Raw coordinates have no transcript concept.
    if ":" in clean and "-" in clean:
        try:
            _, pos_range = clean.split(":")
            int(pos_range.split("-")[0]), int(pos_range.split("-")[1])
            return None
        except Exception:
            pass

    df_features = data.df_features
    gene_id = data.GENE_NAME_MAP.get(clean.upper(), clean)

    mrnas = df_features[(df_features["Parent"] == gene_id) &
                        (df_features["type"] == "mRNA")]
    if mrnas.empty:
        return None

    best = None  # (total_cds_len, transcript_id, cds_df)
    for tid in mrnas["ID"]:
        cds = df_features[(df_features["Parent"] == tid) &
                          (df_features["type"] == "CDS")]
        if cds.empty:
            continue
        total = int((cds["end"] - cds["start"] + 1).sum())
        if best is None or total > best[0]:
            best = (total, tid, cds)
    if best is None:
        return None

    _, transcript_id, cds = best
    cds = cds.sort_values("start")
    chrom = str(cds.iloc[0]["contig"])
    strand = str(cds.iloc[0]["strand"])
    intervals = [(int(r["start"]), int(r["end"])) for _, r in cds.iterrows()]

    name_row = df_features[df_features["ID"] == gene_id]
    gene_name = gene_id
    if not name_row.empty and isinstance(name_row.iloc[0].get("Name"), str):
        gene_name = name_row.iloc[0]["Name"]

    return {
        "gene_id": gene_id,
        "gene_name": gene_name,
        "transcript_id": transcript_id,
        "chrom": chrom,
        "strand": strand,
        "intervals": intervals,
    }


def filter_variants_by_region(ds, chrom: str, start: int, end: int):
    """Slice a variant dataset to ``chrom:start-end``."""
    chrom_mask = ds["variant_chrom"].values == chrom
    pos_values = ds["variant_position"].values
    pos_mask = (pos_values >= start) & (pos_values <= end)
    return ds.isel(variants=chrom_mask & pos_mask)
