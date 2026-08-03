"""FASTA/VCF extraction: variant filters + the response builders.

Ported from the monolith with identical behaviour, including:
  - the advanced variant filters (snp/biallelic/MAF/missing/LD pruning)
  - gene-LIST support: FASTA → one entry = .fasta, many = .zip (one per gene);
    VCF → a single coordinate-sorted file with every gene's rows concatenated.
"""
from __future__ import annotations

import io
import shutil
import tempfile
import zipfile
from pathlib import Path

import numpy as np
from fastapi import Response

from analysis import common as plink
from app import data
from app.services import regions


# ── Variant filtering ────────────────────────────────────────────────────────

def _plink_variant_mask(ds, genotypes, base_mask, *, min_maf, max_missing,
                        ld_prune, ld_window, ld_step, ld_r2):
    """Refine ``base_mask`` with the PLINK2 MAF / missingness / LD filters.

    Runs the *same* engine as the Analysis tab (PLINK2 ``--maf`` / ``--geno`` /
    ``--indep-pairwise``) over the candidate variants, then maps the surviving
    variant IDs back to a boolean mask aligned to the region's variant order.
    Samples are never dropped (no ``--mind``) — extraction keeps every requested
    sample. Returns the refined mask.
    """
    cand = np.flatnonzero(base_mask)
    need_plink = (min_maf and min_maf > 0.0) or \
                 (max_missing is not None and max_missing < 1.0) or ld_prune
    if cand.size == 0 or not need_plink:
        return base_mask
    if ld_prune and genotypes.shape[1] < 50:
        raise ValueError(
            f"LD pruning (PLINK2 --indep-pairwise) needs ≥ 50 samples to estimate "
            f"r², but only {genotypes.shape[1]} are selected. Widen the sample "
            f"filters or turn LD pruning off."
        )

    chrom = str(ds["variant_chrom"].values[cand[0]])
    positions = ds["variant_position"].values[cand]
    ref = ds["variant_allele"][:, 0].values[cand]
    alts = ds["variant_allele"][:, 1:4].values[cand]
    gt = genotypes[cand]                       # (n_cand, n_samp, 2)
    sample_names = [f"s{j}" for j in range(gt.shape[1])]
    ids = [f"v{i}" for i in range(cand.size)]  # map survivors back to cand index

    workdir = tempfile.mkdtemp(prefix="extflt_")
    try:
        plink.write_minimal_vcf(Path(workdir) / "in.vcf", chrom, positions, ref,
                                alts, gt, sample_names, ids=ids)
        args = ["--vcf", "in.vcf", "--allow-extra-chr", "--max-alleles", "2"]
        if min_maf and min_maf > 0.0:
            args += ["--maf", str(min_maf)]
        if max_missing is not None and max_missing < 1.0:
            args += ["--geno", str(max_missing)]
        if ld_prune:
            plink.run_plink2(args + ["--indep-pairwise", str(max(int(ld_window), 2)),
                                     str(max(int(ld_step), 1)), str(ld_r2),
                                     "--out", "prune"], cwd=workdir)
            kept_file = Path(workdir) / "prune.prune.in"
        else:
            plink.run_plink2(args + ["--write-snplist", "--out", "flt"], cwd=workdir)
            kept_file = Path(workdir) / "flt.snplist"

        mask = np.zeros(genotypes.shape[0], dtype=bool)
        if kept_file.exists() and kept_file.stat().st_size > 0:
            for line in kept_file.read_text().splitlines():
                tok = line.strip()
                if tok.startswith("v"):
                    try:
                        mask[cand[int(tok[1:])]] = True
                    except (ValueError, IndexError):
                        pass
        return mask
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def build_extraction_mask(ds, genotypes, *, snp_only, biallelic_only,
                          min_maf, max_missing, ld_prune=False,
                          ld_window=100, ld_step=20, ld_r2=0.1):
    """Boolean mask over a region's variants for the advanced extraction filters.

    Site-type filters (SNP-only, biallelic) are applied from the Pf8 annotations;
    MAF / missingness / LD pruning are delegated to **PLINK2** (``--maf`` /
    ``--geno`` / ``--indep-pairwise``) — the same engine the Analysis tab uses —
    so the VCF slice and the FASTA injection behave identically everywhere.
    """
    n_var = genotypes.shape[0]
    mask = np.ones(n_var, dtype=bool)
    if snp_only and "variant_is_snp" in ds:
        mask &= ds["variant_is_snp"].values.astype(bool)
    if biallelic_only and "variant_numalt" in ds:
        mask &= ds["variant_numalt"].values == 1

    return _plink_variant_mask(
        ds, genotypes, mask, min_maf=min_maf, max_missing=max_missing,
        ld_prune=ld_prune, ld_window=ld_window, ld_step=ld_step, ld_r2=ld_r2,
    )


# ── FASTA builder ────────────────────────────────────────────────────────────

def _fasta_for_item(item, target_list, *, gene_part, filters):
    """Build the multi-FASTA text for a single gene/region entry.

    Returns ``(content, is_cds)``.
    """
    pf8 = data.get_pf8()
    query_region, chrom, start, end = regions.smart_parse_region(item)

    cds_info = regions.resolve_cds(item) if gene_part.lower() == "cds" else None

    ref_seq = pf8.genome_sequence(region=query_region).compute().astype("U1")
    ds = regions.filter_variants_by_region(pf8.variant_calls(), chrom, start, end)

    all_samples = ds["sample_id"].values
    valid_idx, names = [], []
    for s in target_list:
        if s in all_samples:
            valid_idx.append(int(np.where(all_samples == s)[0][0]))
            names.append(s)
    if not valid_idx:
        raise ValueError("No filtered samples found in the variant database.")

    positions = ds["variant_position"].values
    alt_alleles = ds["variant_allele"][:, 1:].values
    genotypes = ds["call_genotype"][:, valid_idx, :].values

    vmask = build_extraction_mask(ds, genotypes, **filters)
    positions = positions[vmask]
    alt_alleles = alt_alleles[vmask]
    genotypes = genotypes[vmask]

    if cds_info:
        # Concatenated CDS reference + genomic-position -> concatenated-index map.
        cds_ref = []
        pos_to_idx = {}
        for (s, e) in cds_info["intervals"]:
            for p in range(s, e + 1):
                off = p - start
                pos_to_idx[p] = len(cds_ref)
                cds_ref.append(ref_seq[off] if 0 <= off < len(ref_seq) else "N")

        minus = cds_info["strand"] == "-"
        header_tag = f"{cds_info['gene_name']} ({cds_info['transcript_id']}) | CDS"

        fasta_parts = []
        for j, sname in enumerate(names):
            seq = list(cds_ref)
            for i, pos in enumerate(positions):
                idx = pos_to_idx.get(int(pos))
                if idx is None:
                    continue  # variant in a UTR/intron — skip for CDS
                gt = genotypes[i, j]
                dom = max(gt)
                if dom == -1:
                    seq[idx] = "N"
                elif dom > 0:
                    base = alt_alleles[i, dom - 1]
                    if base:
                        seq[idx] = base
            full = "".join(seq)
            if minus:
                full = regions._revcomp(full)  # true 5'->3' coding sequence
            wrapped = "\n".join(full[k:k + 80] for k in range(0, len(full), 80))
            fasta_parts.append(f">{sname} | {header_tag} | Pf8\n{wrapped}")
    else:
        fasta_parts = []
        for j, sname in enumerate(names):
            seq = list(ref_seq)
            for i, pos in enumerate(positions):
                ri = pos - start
                if 0 <= ri < len(seq):
                    gt = genotypes[i, j]
                    dom = max(gt)
                    if dom == -1:
                        seq[ri] = "N"
                    elif dom > 0:
                        base = alt_alleles[i, dom - 1]
                        if base:
                            seq[ri] = base
            full = "".join(seq)
            wrapped = "\n".join(full[k:k + 80] for k in range(0, len(full), 80))
            fasta_parts.append(f">{sname} | {query_region} | Pf8\n{wrapped}")

    return "\n".join(fasta_parts) + "\n", bool(cds_info)


def build_fasta_response(input_region, target_list, *, country, gene_part, filters):
    """One entry → plain .fasta; many → .zip with one FASTA per gene."""
    items = regions.split_region_list(input_region)
    country_tag = country.replace(" ", "_")

    if len(items) == 1:
        content, is_cds = _fasta_for_item(
            items[0], target_list, gene_part=gene_part, filters=filters)
        safe = regions.safe_region_name(items[0])
        fname = f"Pf8_{country_tag}_{safe}{'_CDS' if is_cds else ''}.fasta"
        return Response(
            content=content, media_type="text/plain",
            headers={"Content-Disposition": f"attachment; filename={fname}"},
        )

    buf = io.BytesIO()
    used = set()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for item in items:
            content, is_cds = _fasta_for_item(
                item, target_list, gene_part=gene_part, filters=filters)
            safe = regions.safe_region_name(item)
            member = f"Pf8_{country_tag}_{safe}{'_CDS' if is_cds else ''}.fasta"
            base, n = member, 1
            while member in used:
                member = base[:-6] + f"_{n}.fasta"
                n += 1
            used.add(member)
            zf.writestr(member, content)
    buf.seek(0)
    zname = f"Pf8_{country_tag}_{len(items)}genes.zip"
    return Response(
        content=buf.getvalue(), media_type="application/zip",
        headers={"Content-Disposition": f"attachment; filename={zname}"},
    )


# ── VCF builder ──────────────────────────────────────────────────────────────

def build_vcf_response(input_region, target_list, *, country, filters):
    """A list yields a single coordinate-sorted VCF with all genes concatenated."""
    pf8 = data.get_pf8()
    items = regions.split_region_list(input_region)

    names = None              # sample columns (identical across all genes)
    region_strings = []       # human-readable region per gene (for header)
    contigs_seen = []         # contigs in first-seen order
    rows = {}                 # (chrom, pos) -> assembled data line

    def _collect(item):
        nonlocal names
        query_region, chrom, start, end = regions.smart_parse_region(item)
        region_strings.append(query_region)
        if chrom not in contigs_seen:
            contigs_seen.append(chrom)

        ds = regions.filter_variants_by_region(pf8.variant_calls(), chrom, start, end)
        all_samples = ds["sample_id"].values
        valid_idx, item_names = [], []
        for s in target_list:
            if s in all_samples:
                valid_idx.append(int(np.where(all_samples == s)[0][0]))
                item_names.append(s)
        if not valid_idx:
            raise ValueError("No filtered samples found in the variant database.")
        if names is None:
            names = item_names

        positions = ds["variant_position"].values
        ref_alleles = ds["variant_allele"][:, 0].values
        alt_alleles = ds["variant_allele"][:, 1:4].values
        genotypes = ds["call_genotype"][:, valid_idx, :].values

        vmask = build_extraction_mask(ds, genotypes, **filters)
        positions = positions[vmask]
        ref_alleles = ref_alleles[vmask]
        alt_alleles = alt_alleles[vmask]
        genotypes = genotypes[vmask]

        for i in range(len(positions)):
            key = (chrom, int(positions[i]))
            if key in rows:
                continue  # overlapping genes — keep the first occurrence
            alts = [a for a in alt_alleles[i] if a != ""]
            gt_strs = []
            for j in range(len(item_names)):
                a1, a2 = genotypes[i, j]
                gt_strs.append(f"{'.' if a1 == -1 else a1}/{'.' if a2 == -1 else a2}")
            rows[key] = (
                f"{chrom}\t{positions[i]}\t.\t{ref_alleles[i]}\t"
                f"{','.join(alts) if alts else '.'}\t.\t.\t.\tGT\t"
                + "\t".join(gt_strs)
            )

    for item in items:
        _collect(item)

    # Stable contig order: dataset CONTIGS order, then first-seen for the rest.
    try:
        contig_rank = {c: idx for idx, c in enumerate(data.CONTIGS)}
    except Exception:
        contig_rank = {}
    ordered_contigs = sorted(
        contigs_seen,
        key=lambda c: contig_rank.get(c, len(contig_rank) + contigs_seen.index(c)),
    )

    header = [
        "##fileformat=VCFv4.2",
        "##source=Escalante-Pacheco_Lab_Pf8_Proxy_v9",
        f"##region={';'.join(region_strings)}",
    ]
    header += [f"##contig=<ID={c}>" for c in ordered_contigs]
    header += [
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(names or []),
    ]

    order_idx = {c: i for i, c in enumerate(ordered_contigs)}
    data_lines = [rows[k] for k in sorted(rows, key=lambda k: (order_idx[k[0]], k[1]))]

    content = "\n".join(header + data_lines) + "\n"
    country_tag = country.replace(" ", "_")
    if len(items) == 1:
        fname = f"Pf8_{country_tag}_{regions.safe_region_name(items[0])}.vcf"
    else:
        fname = f"Pf8_{country_tag}_{len(items)}genes.vcf"
    return Response(
        content=content, media_type="text/vcf",
        headers={"Content-Disposition": f"attachment; filename={fname}"},
    )
