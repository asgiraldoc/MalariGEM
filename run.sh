#!/usr/bin/env bash
# Launch the Pf8 Proxy fork. Reads PF8_HOST/PF8_PORT from the environment or
# .env (defaults: 0.0.0.0:9000). Run from the project root (this directory).
set -euo pipefail
cd "$(dirname "$0")"

# Load PF8_* from .env for the host/port the launcher itself needs.
if [[ -f .env ]]; then
  set -a; source .env; set +a
fi
HOST="${PF8_HOST:-0.0.0.0}"
PORT="${PF8_PORT:-9000}"

# Prefer an explicit interpreter (PF8_PYTHON, e.g. a conda env's python) if set
# and executable; otherwise rely on PATH.
PY="${PF8_PYTHON:-}"
[[ -n "$PY" && -x "$PY" ]] || PY=python

LOG="api_malariagen.log"

# Foreground (good for systemd/docker/Ctrl-C):  PF8_FOREGROUND=1 bash run.sh
if [[ "${PF8_FOREGROUND:-0}" == "1" ]]; then
  echo "▶ Starting Pf8 Proxy (fork) on ${HOST}:${PORT} (foreground)"
  exec "$PY" -m uvicorn app.main:app --host "$HOST" --port "$PORT"
fi

# Default: detached background, logging to api_malariagen.log.
nohup "$PY" -m uvicorn app.main:app --host "$HOST" --port "$PORT" > "$LOG" 2>&1 &
PID=$!
echo "▶ Pf8 Proxy (fork) started on ${HOST}:${PORT} — PID ${PID}"
echo "  log:  $(pwd)/${LOG}"
echo "  stop: kill ${PID}    (or: pkill -f 'app.main:app')"
