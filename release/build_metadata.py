#!/usr/bin/env python
"""Install the sample-metadata TSV of a local release.

Reads a source metadata TSV (Sample, Study, Country, Admin level 1, Population,
Year, QC pass), then:
  1. fixes known header typos,
  2. normalises Year to a 4-digit year (sources often hold full dates),
  3. optionally assigns Population from a PCA table: KMeans on PC1-PC2, clusters
     labelled <prefix>1..k in ascending PC1 order (deterministic); samples not
     in the PCA get the unclassified label,
  4. checks every VCF sample has a metadata row (samples without one must be
     removed from the call set or given a row before building the release),
  5. writes it to the release's ``metadata_path``.

Usage:
    python release/build_metadata.py --config configs/pk1.json --release local-release \
        --source Pk1_samples.txt --vcf vcf/Chr16_PKNH_MIT_v2.annotated.vcf.gz \
        --pca-tsv pca_ch7.tsv --n-pops 3 --pop-prefix SEA
"""
from __future__ import annotations

import argparse
import subprocess

import numpy as np
import pandas as pd

from _common import load_config, release_path

HEADER_FIXES = {"Admind level 1": "Admin level 1"}


def assign_populations(samples: pd.Series, pca_tsv: str, k: int, prefix: str,
                       unclassified: str) -> pd.Series:
    from sklearn.cluster import KMeans

    pca = pd.read_csv(pca_tsv, sep="\t")
    X = pca[["PC1", "PC2"]].to_numpy()
    km = KMeans(n_clusters=k, n_init=20, random_state=0).fit(X)
    order = np.argsort([X[km.labels_ == c, 0].mean() for c in range(k)])
    remap = {int(old): f"{prefix}{new + 1}" for new, old in enumerate(order)}
    lookup = {sid: remap[int(lab)] for sid, lab in zip(pca["Sample"], km.labels_)}
    pop = samples.map(lookup).fillna(unclassified)
    print("  populations:", pop.value_counts().sort_index().to_dict())
    return pop


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--release", required=True)
    ap.add_argument("--source", required=True, help="source metadata TSV")
    ap.add_argument("--vcf", required=True, help="any one per-chromosome VCF of the call set")
    ap.add_argument("--pca-tsv", help="per-sample PCA table (Sample, PC1, PC2, ...)")
    ap.add_argument("--n-pops", type=int, default=3)
    ap.add_argument("--pop-prefix", default="POP")
    ap.add_argument("--unclassified", default=None,
                    help="label for samples absent from the PCA (default: the prefix)")
    args = ap.parse_args()

    cfg = load_config(args.config)
    out = release_path(args.release, cfg, "metadata_path")

    df = pd.read_csv(args.source, sep="\t", dtype=str)
    df = df.rename(columns={k: v for k, v in HEADER_FIXES.items() if k in df.columns})
    if "Sample" not in df.columns:
        raise SystemExit(f"ERROR: no 'Sample' column in {args.source}")

    if "Year" in df.columns:
        yr = pd.to_datetime(df["Year"], errors="coerce").dt.year
        yr = yr.fillna(pd.to_numeric(df["Year"].str.extract(r"(\d{4})", expand=False),
                                     errors="coerce"))
        df["Year"] = yr.astype("Int64").astype(str).replace("<NA>", "")

    if args.pca_tsv:
        df["Population"] = assign_populations(
            df["Sample"], args.pca_tsv, args.n_pops, args.pop_prefix,
            args.unclassified or args.pop_prefix).values

    listed = subprocess.run(["bcftools", "query", "-l", args.vcf],
                            check=True, capture_output=True, text=True).stdout
    vcf_samples = {s for s in listed.splitlines() if s.strip()}
    missing = vcf_samples - set(df["Sample"])
    if missing:
        raise SystemExit(f"ERROR: {len(missing)} VCF samples have no metadata row, "
                         f"e.g. {sorted(missing)[:5]}")

    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, sep="\t", index=False, na_rep="")
    print(f"OK - {len(df):,} samples -> {out}")
    if "QC pass" in df.columns:
        npass = (df["QC pass"].astype(str).str.upper() == "TRUE").sum()
        print(f"  QC pass: {npass:,} / {len(df):,}")


if __name__ == "__main__":
    main()
