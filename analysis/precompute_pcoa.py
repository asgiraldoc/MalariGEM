"""
One-time precompute of the genome-wide Pf8 PCoA (faithful to PCoA.ipynb).

The notebook computes PCoA ONCE over all QC-pass samples from the precomputed
Sanger mean-genotype distance matrix, then every per-population plot just filters
that single result. We do the same here: run the (slow) eigendecomposition once,
offline, and cache the top-K sample coordinates + proportion-explained so the web
workflow can serve the "global picture" and any metadata-filtered subset instantly.

Steps (mirroring the notebook):
  1. load Pf8 sample metadata,
  2. memory-map the 4.44 GB distance matrix and subset to QC-pass samples,
  3. zero the diagonal,
  4. ``skbio ... pcoa(..., method="eigh")``  (the notebook's method),
  5. cache the top-K coordinates + proportion_explained.

Run once, inside the pf8_api env (it can take ~30-45 min on the full 24,409 set)::

    python -m analysis.precompute_pcoa
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

CACHE_DIR = Path(__file__).resolve().parent.parent / "cache"
MATRIX_PATH = CACHE_DIR / "Pf8_mean_genotype_distance.npy"
NPZ_PATH = CACHE_DIR / "pcoa_qcpass.npz"
META_PATH = CACHE_DIR / "pcoa_qcpass_meta.json"

# Number of principal coordinates to keep (the notebook plots up to PC8).
N_COMPONENTS = 20


def main() -> None:
    from skbio.stats.ordination import pcoa
    import malariagen_data

    t0 = time.time()
    if not MATRIX_PATH.exists():
        raise SystemExit(f"Distance matrix not found at {MATRIX_PATH}. Download it first.")

    print("[1/5] Loading Pf8 sample metadata ...", flush=True)
    pf8 = malariagen_data.Pf8()
    df = pf8.sample_metadata()
    qc = (df["QC pass"] == True).values  # noqa: E712
    ids = df.loc[qc, "Sample"].astype(str).tolist()
    n = int(qc.sum())
    print(f"      total={len(df):,}  QC-pass={n:,}", flush=True)

    print(f"[2/5] Memory-mapping {MATRIX_PATH.name} and subsetting to QC-pass ...", flush=True)
    matrix = np.load(MATRIX_PATH, mmap_mode="r")
    if matrix.shape[0] != len(df):
        raise SystemExit(
            f"matrix rows ({matrix.shape[0]}) != metadata rows ({len(df)}); "
            "ordering mismatch, aborting."
        )
    sub = np.asarray(matrix[qc][:, qc], dtype=np.float64)  # n x n
    print(f"      subset matrix: {sub.shape} ({sub.nbytes / 1e9:.2f} GB float64)", flush=True)

    print("[3/5] Zeroing the diagonal ...", flush=True)
    np.fill_diagonal(sub, 0.0)

    print(f"[4/5] Running PCoA (eigh, top {N_COMPONENTS}) -- this is the slow step ...", flush=True)
    res = pcoa(sub, method="eigh", dimensions=N_COMPONENTS, inplace=True)
    coords = np.asarray(res.samples.values, dtype=np.float32)  # n x K
    prop = np.asarray(res.proportion_explained.values[:coords.shape[1]], dtype=np.float64)
    k = coords.shape[1]
    print(f"      coords: {coords.shape}  | PC1..PC3 = "
          f"{[round(float(p) * 100, 2) for p in prop[:3]]} %", flush=True)

    print("[5/5] Saving cache ...", flush=True)
    CACHE_DIR.mkdir(exist_ok=True)
    np.savez_compressed(
        NPZ_PATH,
        ids=np.array(ids),         # unicode array -> loads without pickle
        coords=coords,
        prop=prop.astype(np.float32),
    )
    meta = {
        "n_samples": n,
        "n_components": int(k),
        "proportion_explained": [float(x) for x in prop],
        "method": "eigh",
        "source_matrix": MATRIX_PATH.name,
        "created": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "elapsed_s": round(time.time() - t0, 1),
    }
    META_PATH.write_text(json.dumps(meta, indent=2))
    print(f"      coords -> {NPZ_PATH}", flush=True)
    print(f"      meta   -> {META_PATH}", flush=True)
    print(f"DONE in {meta['elapsed_s']} s", flush=True)


if __name__ == "__main__":
    main()
