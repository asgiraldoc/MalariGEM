#!/usr/bin/env python
"""Convert per-chromosome VCFs into ONE flat, consolidated variant-calls Zarr in
the layout malariagen_data.PlasmodiumDataResource expects.

1. Per contig: ``allel.vcf_to_zarr`` (out-of-core, chunked) into a temp store.
   scikit-allel computes ``variants/FILTER_PASS``, ``variants/is_snp`` and
   ``variants/numalt``; INFO/FORMAT fields come straight from the VCF.
   Contigs run in parallel worker processes.
2. Concatenate every contig, in config order, into the final store
   (``variants/*`` and ``calldata/*`` as single arrays, plus ``samples``),
   copying block-wise on axis 0 so memory stays bounded.
3. ``zarr.consolidate_metadata`` so ``zarr.open_consolidated`` works.

The VCF for contig ``X`` is the single file in ``--vcf-dir`` matching
``*X*.vcf.gz`` (e.g. ``Chr07_PKNH_07_v2.annotated.vcf.gz``), as produced by
the plasmodium-variant-calling pipeline.

Usage:
    python release/build_variant_zarr.py --config configs/pk1.json \
        --vcf-dir vcf/ --release local-release --only PKNH_MIT_v2   # smoke test
    python release/build_variant_zarr.py --config configs/pk1.json \
        --vcf-dir vcf/ --release local-release --ploidy 2 --jobs 16 # full build
"""
from __future__ import annotations

import argparse
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import allel
import zarr

from _common import load_config, release_path

# Fields pulled from each VCF. is_snp / numalt / FILTER_PASS are computed by allel.
FIELDS = [
    "variants/POS", "variants/CHROM", "variants/REF", "variants/ALT",
    "variants/QUAL", "variants/FILTER_PASS", "variants/numalt", "variants/is_snp",
    "variants/AC", "variants/AF", "variants/AN", "variants/DP", "variants/MQ",
    "calldata/GT", "calldata/AD", "calldata/DP", "calldata/GQ",
    "samples",
]
VARIANT_BLOCK = 50_000  # variants per copy block on axis 0


def find_vcf(vcf_dir: Path, contig: str) -> Path:
    hits = sorted(vcf_dir.glob(f"*{contig}*.vcf.gz"))
    if len(hits) != 1:
        sys.exit(f"ERROR: expected one VCF for {contig} in {vcf_dir}, found {len(hits)}")
    return hits[0]


def build_percontig(contig: str, vcf: Path, store: Path, alt_number: int, ploidy: int):
    if store.exists():
        shutil.rmtree(store)
    t0 = time.time()
    print(f"[{contig}] vcf_to_zarr -> {store.name} (ploidy={ploidy})", flush=True)
    allel.vcf_to_zarr(
        str(vcf), str(store), group="/", region=contig, fields=FIELDS,
        alt_number=alt_number,
        # GT ploidy must match the VCF: 1 = haploid (n, samples, 1), 2 = diploid.
        numbers={"calldata/GT": ploidy},
        log=sys.stdout, overwrite=True,
    )
    root = zarr.open_group(str(store), mode="r")
    n = root["variants/POS"].shape[0]
    print(f"[{contig}] done: {n:,} variants, GT{tuple(root['calldata/GT'].shape)} "
          f"in {time.time() - t0:,.0f}s", flush=True)
    return n


def array_paths(root):
    """Dataset paths under variants/ and calldata/ (everything except `samples`)."""
    for grp in ("variants", "calldata"):
        if grp in root:
            for name in root[grp].array_keys():
                yield f"{grp}/{name}"


def concat_into_final(stores, out_store: Path):
    if out_store.exists():
        shutil.rmtree(out_store)
    # Start from a full copy of the first contig: keeps every array's dtype,
    # chunks and codecs (notably VLen strings for REF/ALT/CHROM/samples).
    shutil.copytree(stores[0], out_store)
    final = zarr.open_group(str(out_store), mode="r+")
    paths = list(array_paths(final))
    total = final["variants/POS"].shape[0]
    for store in stores[1:]:
        g = zarr.open_group(str(store), mode="r")
        n = g["variants/POS"].shape[0]
        print(f"  append {store.name}: {n:,} variants", flush=True)
        for p in paths:
            src, dst = g[p], final[p]
            for start in range(0, n, VARIANT_BLOCK):
                dst.append(src[start:min(start + VARIANT_BLOCK, n)])
        total += n
    print(f"  total {total:,} variants x {final['samples'].shape[0]:,} samples", flush=True)
    zarr.consolidate_metadata(str(out_store))
    print(f"OK - consolidated {out_store}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True, help="species data config (configs/*.json)")
    ap.add_argument("--vcf-dir", required=True, help="directory with per-chromosome VCFs")
    ap.add_argument("--release", required=True, help="local release directory")
    ap.add_argument("--only", help="build a single contig (smoke test, written next to the release)")
    ap.add_argument("--alt-number", type=int, default=2,
                    help="ALT alleles stored (2 keeps allele arrays 2-D as the reader needs)")
    ap.add_argument("--ploidy", type=int, default=2, choices=(1, 2),
                    help="GT ploidy; must match the VCF (diploid calls -> 2)")
    ap.add_argument("--jobs", type=int, default=0,
                    help="parallel per-contig workers (0 = min(n_contigs, 16))")
    ap.add_argument("--keep-tmp", action="store_true")
    args = ap.parse_args()

    cfg = load_config(args.config)
    vcf_dir = Path(args.vcf_dir)
    contigs = [c for c in cfg["reference_contigs"] if args.only in (None, c)]
    if not contigs:
        sys.exit(f"no contig matched --only {args.only}")

    out_store = release_path(args.release, cfg, "variant_calls_zarr_path")
    if args.only:
        out_store = out_store.with_name(f"{out_store.stem}_test_{args.only}.zarr")
    tmp_dir = Path(args.release) / "_tmp_percontig"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    stores = [tmp_dir / f"{c}.zarr" for c in contigs]   # config order = genome order
    vcfs = [find_vcf(vcf_dir, c) for c in contigs]
    jobs = args.jobs or min(len(contigs), 16)

    t0 = time.time()
    if jobs <= 1 or len(contigs) == 1:
        for c, vcf, store in zip(contigs, vcfs, stores):
            build_percontig(c, vcf, store, args.alt_number, args.ploidy)
    else:
        print(f"building {len(contigs)} contigs with {jobs} workers", flush=True)
        with ProcessPoolExecutor(max_workers=jobs) as ex:
            futs = [ex.submit(build_percontig, c, vcf, store, args.alt_number, args.ploidy)
                    for c, vcf, store in zip(contigs, vcfs, stores)]
            for fut in as_completed(futs):
                fut.result()  # re-raise any per-contig failure
    print(f"per-contig stores ready in {time.time() - t0:,.0f}s", flush=True)

    concat_into_final(stores, out_store)
    if not args.keep_tmp:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
