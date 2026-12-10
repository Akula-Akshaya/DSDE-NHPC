#!/bin/bash
# DSDE v2 local sweep, Tier A only: P = 2, 3, 4 (no oversubscription on 4 physical cores).
# Tier B (P = 8, all hardware threads) is NOT run: its stability pilot failed (see warmup_pilot/).
# Writes only under results/wsl_openmpi_v2/. Does not touch results/wsl_openmpi/ or the papers.
#
# Stages: build | gate | design | tierA | analyse | all
set -u

PROJ=/mnt/c/college/sem5/nhpc/nhpc_project
OUT="$PROJ/results/wsl_openmpi_v2"
WORK=/tmp/dsde_v2
BIN="$WORK/src/benchmark"
ROUNDS=2000
WARMUPS=10
SEED=12345
BLOCKS="1 2 3"
MAN="$OUT/manifest.txt"
STAGE="${1:-}"
[ -n "$STAGE" ] || { echo "usage: run_wsl_v2.sh build|gate|design|tierA|analyse|all"; exit 1; }

mkdir -p "$OUT"
log() { echo "$(date -Is) $*" | tee -a "$MAN"; }

# Tier A configurations: P k m d (k <= P-1)
tier_a() {
  for P in 2 3 4; do
    for k in $(seq 1 $((P - 1))); do
      for m in 64 4096 262144; do
        for d in 0.0 1.0; do
          echo "$P $k $m $d"
        done
      done
    done
  done
}

# Only P <= 4 is run here, so no oversubscription flag is ever needed.
# stdin is redirected from /dev/null: mpirun would otherwise consume the config list read by the loops.
run_mpi() { local P=$1; shift; mpirun --bind-to core -np "$P" "$@" < /dev/null; }

stage_build() {
  log "== build"
  rm -rf "$WORK"; mkdir -p "$WORK"
  cp -r "$PROJ/src" "$PROJ/tests" "$WORK/" || { log "copy failed"; exit 2; }
  (cd "$WORK/src" && make clean >/dev/null 2>&1; make) > "$OUT/build.log" 2>&1 || { log "BUILD FAILED"; exit 2; }
  mpicc -std=gnu99 -O2 -Wall -Wextra -I"$WORK/src" -o "$WORK/design_dump" "$WORK/tests/design_dump.c" -lm \
    > "$OUT/build_design_dump.log" 2>&1 || { log "design_dump build FAILED"; exit 2; }
  cp "$BIN" "$OUT/benchmark.bin"
  cp "$WORK/design_dump" "$OUT/design_dump.bin"
  {
    echo "machine: $(lscpu | awk -F: '/Model name/{gsub(/^ +/,"",$2); print $2}')"
    echo "logical_cpus: $(nproc)"
    echo "physical_cores_from_lscpu: $(lscpu | awk -F: '/^Core\(s\) per socket/{gsub(/ /,"",$2); print $2}')"
    echo "wsl_mem_total_mb: $(free -m | awk 'NR==2{print $2}')"
    echo "os: $(. /etc/os-release; echo $PRETTY_NAME)"
    echo "gcc: $(gcc --version | head -1)"
    echo "mpi: $(mpirun --version | head -1)"
    echo "compiler_warnings: $(grep -ci warning "$OUT/build.log")"
    echo "binary_md5: $(md5sum "$BIN" | cut -d' ' -f1)"
    echo "design_dump_md5: $(md5sum "$WORK/design_dump" | cut -d' ' -f1)"
    echo "source_mtimes:"
    ls -l --time-style=+%Y-%m-%dT%H:%M:%S "$PROJ"/src/*.c "$PROJ"/src/*.h | awk '{print "  "$6" "$7}'
    echo "build_note: binary built in $WORK/src; earlier v1 binary was built in another path, so hashes differ only by -g debug paths"
  } > "$OUT/build_manifest.txt"
  cat "$OUT/build_manifest.txt" >> "$MAN"
  # warm-up pilot evidence, copied from the scratchpad (no new run)
  mkdir -p "$OUT/warmup_pilot"
  cp /mnt/c/Users/Krishna/AppData/Local/Temp/claude/s/774065326749/scratchpad/pilot_out/*.csv "$OUT/warmup_pilot/" 2>/dev/null
  log "build ok"
}

stage_gate() {
  log "== gate (validation, -v, 1 round, every Tier A configuration)"
  local G="$OUT/gate"; mkdir -p "$G"
  : > "$G/gate_summary.txt"
  local fails=0
  while read -r P k m d; do
    tag="P${P}_k${k}_m${m}_d${d}"
    run_mpi "$P" "$BIN" -k "$k" -m "$m" -d "$d" -r 1 -w 0 -v -s "$SEED" > "$G/$tag.csv" 2> "$G/$tag.err"
    rc=$?
    ok=$(grep -c "Validation OK" "$G/$tag.err")
    bad=$(grep -c -E "VALIDATION (FAILED|ERROR)" "$G/$tag.err")
    echo "gate $tag rc=$rc ok=$ok bad=$bad" >> "$G/gate_summary.txt"
    if [ "$rc" -ne 0 ] || [ "$bad" -ne 0 ] || [ "$ok" -lt 1 ]; then fails=$((fails + 1)); fi
  done < <(tier_a)
  log "gate done: failures=$fails (see gate/gate_summary.txt)"
  [ "$fails" -eq 0 ] || { log "GATE FAILED"; exit 3; }
}

stage_design() {
  log "== design audit (every round: sums, maxima, in/out consistency)"
  local D="$OUT/design"; mkdir -p "$D"
  while read -r P k m d; do
    tag="P${P}_k${k}_d${d}"
    [ -f "$D/$tag.csv" ] && continue
    "$OUT/design_dump.bin" "$P" "$k" "$d" "$ROUNDS" "$SEED" > "$D/$tag.csv" 2> "$D/$tag.err"
    rc=$?
    echo "design $tag rc=$rc" >> "$D/design_summary.txt"
    [ "$rc" -eq 0 ] || { log "DESIGN FAILED $tag"; exit 4; }
  done < <(tier_a | awk '{print $1, $2, 0, $4}' | sort -u)
  log "design audit done"
}

stage_tierA() {
  log "== Tier A timed sweep: blocks=$BLOCKS rounds=$ROUNDS warmups=$WARMUPS seed=$SEED"
  # resource sampler (reads /proc only; stopped at the end of the stage)
  ( while true; do echo "$(date -Is) $(cat /proc/loadavg) | $(free -m | awk 'NR==2{print "used_mb="$3" avail_mb="$7}')"; sleep 10; done ) \
    > "$OUT/resources.log" 2>&1 &
  local SAMPLER=$!
  local start_all=$(date +%s)
  for b in $BLOCKS; do
    local B="$OUT/tierA/block$b"; mkdir -p "$B"
    while read -r P k m d; do
      tag="P${P}_k${k}_m${m}_d${d}"
      [ -s "$B/$tag.csv" ] && continue
      t0=$(date +%s)
      run_mpi "$P" "$BIN" -k "$k" -m "$m" -d "$d" -r "$ROUNDS" -w "$WARMUPS" -s "$SEED" > "$B/$tag.csv" 2> "$B/$tag.err"
      rc=$?
      rows=$(($(wc -l < "$B/$tag.csv") - 1))
      echo "block$b $tag rc=$rc rows=$rows (expect $((4 * ROUNDS))) wall_s=$(( $(date +%s) - t0 ))" >> "$OUT/tierA/run_log.txt"
    done < <(tier_a)
    log "block $b done"
  done
  kill $SAMPLER 2>/dev/null
  log "Tier A wall time: $(( $(date +%s) - start_all )) s"
}

stage_analyse() {
  log "== analyse"
  python3 "$PROJ/scripts/analyse_v2.py" "$OUT" "$ROUNDS" "$(echo $BLOCKS | tr ' ' ',')" | tee -a "$MAN"
}

case "$STAGE" in
  build)   stage_build ;;
  gate)    stage_gate ;;
  design)  stage_design ;;
  tierA)   stage_tierA ;;
  analyse) stage_analyse ;;
  all)     stage_build && stage_gate && stage_design && stage_tierA && stage_analyse ;;
  *) echo "unknown stage $STAGE"; exit 1 ;;
esac
