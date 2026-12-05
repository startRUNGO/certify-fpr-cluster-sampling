#!/usr/bin/env bash
# P5a Sudan confirmation: VM wrapper (SPEC v2 section 5).  WRITTEN, NOT RUN.
# Usage: run_sudan_vm.sh <index|construct-calib|construct-montage|construct-full|infer|eval>
# Step inputs come from the environment (all required for the step that needs them):
#   index              : EXCLUDE_LIST EXCLUDE_SHA   (tsv of undecodable images, erratum E2, and its sha256)
#   construct-calib    : INDEX_DIR INDEX_SHA
#   construct-montage  : INDEX_DIR INDEX_SHA CALIB_REPORT CALIB_SHA
#   construct-full     : INDEX_DIR INDEX_SHA CALIB_REPORT CALIB_SHA VISUAL_OK        (e.g. VISUAL_OK=GS,SOR)
#   infer              : CROPS_DIR MANIFEST_SHA
#   eval (v2: on the VM): CONSTRUCT_DIR MANIFEST_SHA FULL_REPORT_SHA INFER_DIR INFER_SUMS_SHA SP_JSON   [optional: NIHVAL_DIR (diagnostic refit), YOUDEN + YOUDEN_SHA]
# Optional: SUD (default <DATA>/p5a_sudan_20261204T114455Z), VMH (default ~/P5_StainRef), PY (python of the pyproject env), FROZEN_ROOT (layout results_src/.., stage1/..).
# Checks, in ONE command, before launching (exit 3 if any fails): no other chained job in $VMH/PIDS, MemAvailable >= 12 GB, /data use < 90 %, the ledger has an OPEN start line for this
# step (the ledger line is written beforehand by a separate command; this script only READS the ledger), the output directory does not exist.
# Launch: nohup nice -n 19 taskset -c 0-7 python -I -B ... ; 60 s later `uptime` is appended to <log>.uptime.  Writes nothing under /tmp, deletes nothing.
set -euo pipefail
STEP="${1:?usage: run_sudan_vm.sh <index|construct-calib|construct-montage|construct-full|infer|eval>}"
case "$STEP" in index|construct-calib|construct-montage|construct-full|infer|eval) ;; *) echo "unknown step $STEP" >&2; exit 2;; esac
SUD="${SUD:-<DATA>/p5a_sudan_20261204T114455Z}"
VMH="${VMH:-$HOME/P5_StainRef}"
PY="${PY:-<VM_HOME>/miniconda3/envs/pyproject/bin/python}"
FROZEN_ROOT="${FROZEN_ROOT:-$VMH}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LEDGER="$SUD/LEDGER_sudan.tsv"
UTC="$(date -u +%Y%m%dT%H%M%SZ)"
fail() { echo "REFUSED: $*" >&2; exit 3; }

# ---- checks (one command, no side effects) ----
if [ -f "$VMH/PIDS" ]; then
  while read -r pid _rest; do
    case "$pid" in ''|*[!0-9]*) continue;; esac
    if kill -0 "$pid" 2>/dev/null; then fail "another job is alive (pid $pid listed in $VMH/PIDS)"; fi
  done < "$VMH/PIDS"
fi
MEMKB="$(awk '/^MemAvailable:/{print $2}' /proc/meminfo)"
[ "${MEMKB:-0}" -ge $((12*1024*1024)) ] || fail "MemAvailable ${MEMKB} kB < 12 GB"
USE="$(df --output=pcent /data | tail -1 | tr -dc '0-9')"
[ "${USE:-100}" -lt 90 ] || fail "/data use ${USE}% >= 90%"
[ -f "$LEDGER" ] || fail "ledger $LEDGER does not exist"
LAST="$(awk -F'\t' -v s="$STEP" '$1 !~ /^#/ && $2==s {last=$3} END{print last}' "$LEDGER")"
case "$LAST" in 开始|start|START|begin) ;; *) fail "ledger has no open start line for step $STEP (last event: '${LAST}')";; esac

# ---- step arguments ----
need() { for v in "$@"; do [ -n "${!v:-}" ] || fail "environment variable $v is required for $STEP"; done; }
case "$STEP" in
  index)
    need EXCLUDE_LIST EXCLUDE_SHA; OUT="$SUD/index_$UTC"; SCRIPT=sudan_index.py
    ARGS=(--sud "$SUD" --out "$OUT" --ledger "$LEDGER" --exclude_list "$EXCLUDE_LIST" --exclude_sha "$EXCLUDE_SHA");;
  construct-calib)
    need INDEX_DIR INDEX_SHA; OUT="$SUD/construct_$UTC"; SCRIPT=sudan_construct.py
    ARGS=(--stage calib --sud "$SUD" --index_dir "$INDEX_DIR" --index_sha "$INDEX_SHA" --out "$OUT" --root "$FROZEN_ROOT" --ledger "$LEDGER");;
  construct-montage)
    need INDEX_DIR INDEX_SHA CALIB_REPORT CALIB_SHA; OUT="$SUD/construct_$UTC"; SCRIPT=sudan_construct.py
    ARGS=(--stage montage --sud "$SUD" --index_dir "$INDEX_DIR" --index_sha "$INDEX_SHA" --calib_report "$CALIB_REPORT" --calib_sha "$CALIB_SHA" --out "$OUT" --root "$FROZEN_ROOT" --ledger "$LEDGER");;
  construct-full)
    need INDEX_DIR INDEX_SHA CALIB_REPORT CALIB_SHA VISUAL_OK; OUT="$SUD/construct_$UTC"; SCRIPT=sudan_construct.py
    ARGS=(--stage full --sud "$SUD" --index_dir "$INDEX_DIR" --index_sha "$INDEX_SHA" --calib_report "$CALIB_REPORT" --calib_sha "$CALIB_SHA" --visual_ok "$VISUAL_OK" --out "$OUT" --root "$FROZEN_ROOT" --ledger "$LEDGER");;
  infer)
    need CROPS_DIR MANIFEST_SHA; OUT="$VMH/runs/sudan_infer_$UTC"; SCRIPT=sudan_infer.py
    ARGS=(--crops_dir "$CROPS_DIR" --manifest_sha "$MANIFEST_SHA" --out "$OUT" --sud "$SUD" --ledger "$LEDGER" --ckpt_dir "${SUDAN_CKPT_DIR:-$FROZEN_ROOT/results_src/m5/vendor}");;
  eval)
    need CONSTRUCT_DIR MANIFEST_SHA FULL_REPORT_SHA INFER_DIR INFER_SUMS_SHA SP_JSON; OUT="$VMH/runs/sudan_confirm_$UTC"; SCRIPT=sudan_confirm_eval.py
    ARGS=(--root "$FROZEN_ROOT" --construct_dir "$CONSTRUCT_DIR" --manifest_sha "$MANIFEST_SHA" --full_report_sha "$FULL_REPORT_SHA" --infer_dir "$INFER_DIR" --infer_sums_sha "$INFER_SUMS_SHA" --sp_json "$SP_JSON" --out "$OUT" --ledger "$LEDGER")
    [ -z "${NIHVAL_DIR:-}" ] || ARGS+=(--nihval_dir "$NIHVAL_DIR")
    [ -z "${YOUDEN:-}" ] || ARGS+=(--youden "$YOUDEN" --youden_sha "${YOUDEN_SHA:?YOUDEN needs YOUDEN_SHA}");;
esac
[ ! -e "$OUT" ] || fail "output directory exists: $OUT"
mkdir -p "$VMH/logs"
LOG="$VMH/logs/sudan_${STEP}_${UTC}.log"
[ ! -e "$LOG" ] || fail "log exists: $LOG"

# ---- launch ----
export SUDAN_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 NPROC=4 SUDAN_FROZEN_ROOT="$FROZEN_ROOT"
set -o noclobber
nohup nice -n 19 taskset -c 0-7 "$PY" -I -B "$HERE/$SCRIPT" "${ARGS[@]}" > "$LOG" 2>&1 &
PID=$!
disown "$PID" 2>/dev/null || true
echo "started pid $PID step $STEP out $OUT log $LOG (UTC $UTC)"
nohup bash -c 'sleep 60; date -u; uptime' > "$LOG.uptime" 2>&1 &
disown 2>/dev/null || true
