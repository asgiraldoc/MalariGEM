#!/usr/bin/env bash
# Start/stop/status for the MalariGEM species instances listed in services.conf.
# Usage: ./manage_all.sh {start|stop|restart|status} [especie|all]
#   especie: a name from services.conf, or all (default: all)
#
# Env: MALARIGEM_ROOT (default: cwd), MALARIGEM_PYTHON (python with the app deps),
#      MALARIGEM_SERVICES (default: $MALARIGEM_ROOT/services.conf)
#
# Launches uvicorn directly (does NOT call each proxy's own run.sh) because
# run.sh does `pkill -f 'uvicorn app.main:app'` on start, which matches every
# species' process, not just its own. PIDs are tracked per-service in .pids/
# so start/stop only ever touch the one process they're responsible for.
set -uo pipefail

ROOT="${MALARIGEM_ROOT:-$(pwd)}"
PY="${MALARIGEM_PYTHON:-python}"
SERVICES_FILE="${MALARIGEM_SERVICES:-$ROOT/services.conf}"
LOG_DIR="$ROOT/logs"
PID_DIR="$ROOT/.pids"
mkdir -p "$LOG_DIR" "$PID_DIR"

# name:folder:port, one per line (see services.example.conf)
[[ -f "$SERVICES_FILE" ]] || { echo "missing $SERVICES_FILE (copy services.example.conf)"; exit 1; }
SERVICES=()
while IFS= read -r line; do
  [[ -z "$line" || "$line" == "#"* ]] && continue
  IFS=: read -r n f p <<< "$line"
  SERVICES+=("$n:$ROOT/$f:$p")
done < "$SERVICES_FILE"

all_names() { for s in "${SERVICES[@]}"; do echo "${s%%:*}"; done; }

lookup() {
  local target="$1"
  for s in "${SERVICES[@]}"; do
    IFS=':' read -r n f p <<< "$s"
    if [[ "$n" == "$target" ]]; then echo "$f $p"; return 0; fi
  done
  return 1
}

is_alive() { local pid="$1"; [[ -n "$pid" ]] && kill -0 "$pid" 2>/dev/null; }

port_code() {
  curl -s -o /dev/null -w "%{http_code}" --max-time 3 "http://localhost:$1" 2>/dev/null
}

start_one() {
  local name="$1" info folder port pidfile pid
  info=$(lookup "$name") || { echo "  [$name] unknown service"; return 1; }
  read -r folder port <<< "$info"
  pidfile="$PID_DIR/$name.pid"

  if [[ -f "$pidfile" ]] && is_alive "$(cat "$pidfile")"; then
    echo "  [$name] already running (PID $(cat "$pidfile"), port $port)"
    return 0
  fi
  if [[ ! -d "$folder" ]]; then
    echo "  [$name] FAIL — folder not found: $folder"
    return 1
  fi

  # Two separate statements, not `cd X && nohup Y &`: backgrounding a
  # compound "A && B" list forks an extra shell to sequence it, so $!
  # would capture that wrapper's PID instead of nohup/uvicorn's — and a
  # stop/restart would then kill the wrapper while uvicorn kept the port.
  (
    cd "$folder" || exit 1
    nohup "$PY" -m uvicorn app.main:app --host 0.0.0.0 --port "$port" \
      > "$LOG_DIR/$name.log" 2>&1 &
    echo $! > "$pidfile"
  )

  sleep 1
  pid=$(cat "$pidfile" 2>/dev/null || true)
  if is_alive "$pid"; then
    echo "  [$name] started (PID $pid, port $port)"
    return 0
  fi
  echo "  [$name] FAIL — process died immediately, check $LOG_DIR/$name.log"
  return 1
}

stop_one() {
  local name="$1" pidfile pid
  pidfile="$PID_DIR/$name.pid"

  if [[ ! -f "$pidfile" ]]; then
    echo "  [$name] not tracked (no pidfile) — nothing to stop"
    return 0
  fi
  pid=$(cat "$pidfile")
  if ! is_alive "$pid"; then
    echo "  [$name] not running (stale pidfile removed)"
    rm -f "$pidfile"
    return 0
  fi

  kill -TERM "$pid" 2>/dev/null
  for _ in $(seq 1 10); do
    is_alive "$pid" || break
    sleep 1
  done
  if is_alive "$pid"; then
    kill -KILL "$pid" 2>/dev/null
    sleep 1
  fi
  if is_alive "$pid"; then
    echo "  [$name] FAIL — could not stop PID $pid"
    return 1
  fi
  rm -f "$pidfile"
  echo "  [$name] stopped"
  return 0
}

status_one() {
  local name="$1" info folder port pidfile pid pid_status code http
  info=$(lookup "$name") || { echo "  [$name] unknown service"; return 1; }
  read -r folder port <<< "$info"
  pidfile="$PID_DIR/$name.pid"
  pid_status="down"

  if [[ -f "$pidfile" ]]; then
    pid=$(cat "$pidfile")
    if is_alive "$pid"; then pid_status="up (PID $pid)"; else pid_status="down (stale pidfile)"; fi
  else
    pid=$(pgrep -f "uvicorn app.main:app --host 0.0.0.0 --port $port" | head -1 || true)
    [[ -n "$pid" ]] && pid_status="up (PID $pid, untracked)"
  fi

  code=$(port_code "$port")
  [[ "$code" == "200" ]] && http="200 OK" || http="$code"

  printf "  %-6s port %-5s pid: %-24s http: %s\n" "$name" "$port" "$pid_status" "$http"
  [[ "$pid_status" == up* && "$code" == "200" ]]
}

usage() {
  cat <<USAGE
Usage: $0 {start|stop|restart|status} [especie|all]
  especie: a name from services.conf, or all (default: all)
USAGE
}

cmd="${1:-}"
target="${2:-all}"
[[ -z "$cmd" ]] && { usage; exit 1; }

targets=()
if [[ "$target" == "all" ]]; then
  while read -r n; do targets+=("$n"); done < <(all_names)
else
  targets=("$target")
fi

failed=()
case "$cmd" in
  start)
    for n in "${targets[@]}"; do start_one "$n" || failed+=("$n"); done
    ;;
  stop)
    for n in "${targets[@]}"; do stop_one "$n" || failed+=("$n"); done
    ;;
  restart)
    for n in "${targets[@]}"; do
      stop_one "$n"
      start_one "$n" || failed+=("$n")
    done
    ;;
  status)
    # Informational only — a service being down (e.g. before its release
    # is built) is not a script failure.
    for n in "${targets[@]}"; do status_one "$n" || true; done
    ;;
  *)
    usage; exit 1
    ;;
esac

if [[ "$target" == "all" && ${#failed[@]} -gt 0 ]]; then
  echo
  echo "FAILED: ${failed[*]}"
  exit 1
fi
exit 0
