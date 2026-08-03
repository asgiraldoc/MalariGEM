#!/usr/bin/env bash
# Unzip the Pf8 variant-calls zarr into the local offline release folder, then
# make sure its consolidated metadata (.zmetadata) exists. Idempotent-ish:
# safe to re-run (unzip -o overwrites). LONG job (~1.9 TB).
#
# Configure via env vars (or edit the defaults below):
#   PF8_ZARR_ZIP   path to the downloaded Pf8.zarr.zip
#   PF8_LOCAL_DIR  destination local-release root (must contain metadata/
#                  reference/ annotations/, alongside the zarr/ this script fills)
set -euo pipefail

ZIP="${PF8_ZARR_ZIP:?Set PF8_ZARR_ZIP to the path of Pf8.zarr.zip}"
DEST="${PF8_LOCAL_DIR:?Set PF8_LOCAL_DIR to the local-release root}/zarr"
PY=python

echo "[$(date '+%F %T')] START unzip $ZIP -> $DEST"
mkdir -p "$DEST"

# -o overwrite, -q quiet (avoid millions of lines), exclude notebook checkpoints.
unzip -o -q "$ZIP" -d "$DEST" -x '*.ipynb_checkpoints*'
echo "[$(date '+%F %T')] unzip DONE"

echo "[$(date '+%F %T')] ensuring consolidated metadata (.zmetadata)…"
"$PY" - "$DEST" <<'PYEOF'
import sys, os, zarr
dest = sys.argv[1]
if os.path.exists(os.path.join(dest, ".zmetadata")):
    print("  .zmetadata already present — verifying it opens…")
    zarr.open_consolidated(dest)
    print("  OK (consolidated)")
else:
    print("  .zmetadata missing — consolidating now…")
    zarr.consolidate_metadata(dest)
    print("  consolidated.")
PYEOF
echo "[$(date '+%F %T')] ALL DONE — local zarr ready at $DEST"
