#!/usr/bin/env python
"""Build the reference-genome Zarr expected by malariagen_data.PlasmodiumDataResource.

Writes one top-level Zarr array per core contig listed in the data config
(``root[contig]`` = 1-D ``S1`` array of the sequence) and consolidates the
metadata so ``zarr.open_consolidated`` works. Contigs not listed in the config
(unplaced / archived contigs) are skipped.

Usage:
    python release/build_reference_zarr.py --config configs/pk1.json \
        --fasta ref/PlasmoDB-68_PknowlesiH_Genome.fasta --release local-release
"""
from __future__ import annotations

import argparse
import sys

import numpy as np
import zarr

from _common import load_config, release_path


def iter_fasta(path):
    """Yield (contig_id, sequence). Header id = first whitespace token."""
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True, help="species data config (configs/*.json)")
    ap.add_argument("--fasta", required=True, help="reference genome FASTA")
    ap.add_argument("--release", required=True, help="local release directory")
    args = ap.parse_args()

    cfg = load_config(args.config)
    want = list(cfg["reference_contigs"])
    out = release_path(args.release, cfg, "reference_path")

    root = zarr.open_group(str(out), mode="w")
    written = []
    for contig, seq in iter_fasta(args.fasta):
        if contig not in want:
            continue
        arr = np.frombuffer(seq.upper().encode("ascii"), dtype="S1")
        root.create_dataset(contig, data=arr, chunks=(200_000,), overwrite=True)
        written.append(contig)
        print(f"  {contig:>16}  {len(arr):>11,} bp")
    missing = set(want) - set(written)
    if missing:
        sys.exit(f"ERROR: contigs not found in FASTA: {sorted(missing)}")
    zarr.consolidate_metadata(str(out))
    print(f"OK - wrote {len(written)} contigs to {out} (consolidated)")


if __name__ == "__main__":
    main()
