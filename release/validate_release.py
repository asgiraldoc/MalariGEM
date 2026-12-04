#!/usr/bin/env python
"""Validate a local release end to end through the malariagen_data reader.

Opens metadata, genome, annotations and variant calls, prints per-contig counts
and slices the first contig to confirm extraction works.

Usage:
    python release/validate_release.py --config configs/pk1.json --release local-release
"""
from __future__ import annotations

import argparse

import numpy as np
from malariagen_data.plasmodium import PlasmodiumDataResource

from _common import load_config


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--release", required=True)
    args = ap.parse_args()

    first = load_config(args.config)["reference_contigs"][0]
    res = PlasmodiumDataResource(data_config=args.config, url=args.release)
    print("contigs:", len(res.contigs))
    print("metadata:", res.sample_metadata().shape)
    print("genome_features:", res.genome_features(attributes=["Name", "ID"]).shape)
    seq = res.genome_sequence(f"{first}:1-50").compute()
    print(f"genome {first}:1-50:", b"".join(seq).decode())

    ds = res.variant_calls()
    n = ds.sizes["variants"]
    print(f"variant_calls: {n:,} variants x {ds.sizes['samples']:,} samples")
    print("  call_genotype:", tuple(ds["call_genotype"].shape))
    print(f"  FILTER_PASS: {int(ds['variant_filter_pass'].values.sum()):,} / {n:,}")
    chrom = ds["variant_chrom"].values
    for c, k in zip(*np.unique(chrom, return_counts=True)):
        print(f"    {c}: {k:,}")
    pos = ds.isel(variants=(chrom == first))["variant_position"].values
    print(f"  {first} POS range: {int(pos.min())}-{int(pos.max())}")
    print("\nRELEASE VALID")


if __name__ == "__main__":
    main()
