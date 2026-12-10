#!/bin/bash
# run_wsl_local.sh -- local execution driver for the DSDE experiments.
#
# AUTHORISED ALTERNATIVE ENVIRONMENT (the shared cluster's PBS jobs are held by the server).
# Machine: WSL2 Ubuntu 22.04 on a Windows host, 8 logical cores, 15 GB RAM, shared memory only.
# MPI: Open MPI 4.1.2 (not Intel MPI 2018 as on the cluster). Single node.
# Consequence: any run with P > 8 is OVERSUBSCRIBED (processes share 8 cores with --oversubscribe).
# Timings for P > 8 measure scheduling as much as communication. This is stated in the paper.
#
# Usage: run_wsl_local.sh {build|validate|reproduction|extension|analyse}
# Results: <project>/results/wsl_openmpi/...  Build and runs happen in WSL-native /tmp/dsde_exp.

set -u
PROJ=/mnt/c/college/sem5/nhpc/nhpc_project
WORK=/tmp/dsde_exp
OUT="$PROJ/results/wsl_openmpi"
BIN="$WORK/benchmark.bin"       # executed from the WSL-native filesystem (archived copy in $OUT)
STAGE="$1"
if [ -z "$STAGE" ]; then echo "usage: run_wsl_local.sh build|validate|reproduction|extension|analyse"; exit 1; fi
mkdir -p "$OUT"

do_build() {
  rm -rf "$WORK"; mkdir -p "$WORK"
  cp -r "$PROJ/src" "$PROJ/tests" "$WORK/" || exit 2
  (cd "$WORK/src" && make clean >/dev/null 2>&1; make) > "$OUT/build.log" 2>&1 || { echo "BUILD FAILED"; exit 2; }
  cp "$WORK/src/benchmark" "$BIN"
  cp "$BIN" "$OUT/benchmark.bin"   # archived copy of the exact binary used
  {
    echo "machine WSL2 Ubuntu-22.04, $(nproc) logical cores, $(free -g | awk '/Mem:/{print $2}') GB RAM"
    echo "mpi $(mpirun --version | head -1)"
    echo "binary_md5 $(md5sum "$BIN" | cut -d' ' -f1)"
    echo "source_md5 $(cd "$WORK/src" && cat *.c *.h Makefile | md5sum | cut -d' ' -f1)"
    echo "build_date $(date -Is)"
  } > "$OUT/build_manifest.txt"
  cat "$OUT/build_manifest.txt"
  grep -c warning "$OUT/build.log" | sed 's/^/compiler_warnings /'
}

# mpirun for P processes on this 8-core machine
run_mpi() {
  # Open MPI sees 4 slots here (4 physical cores, 2 hardware threads each). P > 4 is oversubscribed.
  local P=$1; shift
  if [ "$P" -gt 4 ]; then
    mpirun --oversubscribe -np "$P" "$@"
  else
    mpirun -np "$P" "$@"
  fi
}

do_validate() {
  local V="$OUT/validation"; mkdir -p "$V"
  mpicc -std=gnu99 -O2 -Wall -Wextra -I"$WORK/src" -o "$V/gen_audit" "$WORK/tests/gen_audit.c" -lm \
     && "$V/gen_audit" > "$V/gen_audit.csv" 2> "$V/gen_audit.err"
  echo "gen_audit rc=$? $(cat "$V/gen_audit.err")"
  local SUM="$V/summary.txt"; : > "$SUM"
  local pass=0 fail=0 total=0
  for P in 2 3 4 5 8; do
    for k in $(for x in 1 2 $((P-1)); do [ "$x" -le $((P-1)) ] && echo $x; done | sort -un); do
      for d in 0.0 1.5 3.0; do
        for m in 1 64 4096; do
          total=$((total+1))
          tag="P${P}_k${k}_d${d}_m${m}"
          run_mpi "$P" "$BIN" -k "$k" -m "$m" -d "$d" -r 2 -w 1 -v \
              > "$V/$tag.csv" 2> "$V/$tag.err"
          rc=$?
          ok=$(grep -c "Validation OK" "$V/$tag.err")
          bad=$(grep -c -E "VALIDATION (FAILED|ERROR)" "$V/$tag.err")
          if [ $rc -eq 0 ] && [ "$bad" -eq 0 ] && [ "$ok" -eq 8 ]; then
            pass=$((pass+1)); st=PASS
          else
            fail=$((fail+1)); st=FAIL
          fi
          echo "$st $tag rc=$rc ok=$ok bad=$bad" >> "$SUM"
        done
      done
    done
  done
  echo "validation total=$total pass=$pass fail=$fail" | tee -a "$SUM"
}

# gate one configuration: 4 protocols x 1 rep with -v
gate() {  # args: dir tag P k m d
  local dir=$1 tag=$2 P=$3 k=$4 m=$5 d=$6
  run_mpi "$P" "$BIN" -k "$k" -m "$m" -d "$d" -r 1 -w 0 -v \
      > "$dir/gate/$tag.csv" 2> "$dir/gate/$tag.err"
  local rc=$?
  local ok bad
  ok=$(grep -c "Validation OK" "$dir/gate/$tag.err")
  bad=$(grep -c -E "VALIDATION (FAILED|ERROR)" "$dir/gate/$tag.err")
  echo "gate $tag rc=$rc ok=$ok bad=$bad" >> "$dir/manifest.txt"
  [ $rc -eq 0 ] && [ "$bad" -eq 0 ] && [ "$ok" -eq 4 ]
}

do_reproduction() {
  local R="$OUT/reproduction"; mkdir -p "$R/raw" "$R/gate"
  local M="$R/manifest.txt"; : > "$M"
  echo "binary_md5 $(md5sum "$BIN" | cut -d' ' -f1)" >> "$M"
  for P in 8 16 32 64; do
    gate "$R" "P${P}_k6_m512_d0.0" "$P" 6 512 0.0 || { echo "GATE FAILED P=$P" >> "$M"; echo "GATE FAILED P=$P"; exit 3; }
  done
  local ALL_OK=1
  for P in 8 16 32 64; do
    tag="repro_P${P}_k6_m512_d0.0"
    start=$(date +%s)
    run_mpi "$P" "$BIN" -k 6 -m 512 -d 0.0 -r 1000 -w 5 > "$R/raw/$tag.csv" 2> "$R/raw/$tag.err"
    rc=$?
    rows=$(( $(wc -l < "$R/raw/$tag.csv") - 1 ))
    echo "timed $tag rc=$rc rows=$rows (expect 4000) wall_s=$(( $(date +%s) - start ))" >> "$M"
    [ $rc -eq 0 ] && [ "$rows" -eq 4000 ] || ALL_OK=0
  done
  if [ $ALL_OK -eq 1 ]; then echo "reproduction_complete 1" >> "$M"; else echo "reproduction_complete 0" >> "$M"; fi
  echo "reproduction_complete=$ALL_OK"
}

do_extension() {
  local E="$OUT/extension"; mkdir -p "$E/raw" "$E/gate"
  local M="$E/manifest.txt"; : > "$M"
  # Guard: the reproduction must have completed with the same binary
  grep -q '^reproduction_complete 1$' "$OUT/reproduction/manifest.txt" || { echo "reproduction not complete; extension blocked"; exit 5; }
  [ "$(awk '$1=="binary_md5"{print $2}' "$OUT/reproduction/manifest.txt")" = "$(md5sum "$BIN" | cut -d' ' -f1)" ] \
     || { echo "binary checksum mismatch; extension blocked"; exit 5; }
  mpicc -std=gnu99 -O2 -Wall -Wextra -I"$WORK/src" -o "$E/design_check" "$WORK/tests/design_check.c" -lm || exit 2
  "$E/design_check" 32 2 0.0 0.5 1.0 > "$E/design_check.csv" 2> "$E/design_check.err"
  local dc=$?
  echo "design_check rc=$dc" >> "$M"; cat "$E/design_check.csv" >> "$M"
  [ $dc -eq 0 ] || { echo "DESIGN CHECK FAILED"; exit 3; }
  for m in 64 4096 262144; do
    for d in 0.0 0.5 1.0; do
      tag="ext_P32_k2_m${m}_d${d}"
      gate "$E" "$tag" 32 2 "$m" "$d" || { echo "GATE FAILED $tag" >> "$M"; echo "GATE FAILED $tag"; exit 4; }
      start=$(date +%s)
      run_mpi 32 "$BIN" -k 2 -m "$m" -d "$d" -r 200 -w 5 > "$E/raw/$tag.csv" 2> "$E/raw/$tag.err"
      rc=$?
      rows=$(( $(wc -l < "$E/raw/$tag.csv") - 1 ))
      echo "timed $tag rc=$rc rows=$rows (expect 800) wall_s=$(( $(date +%s) - start ))" >> "$M"
    done
  done
  echo "extension done"
}

do_analyse() {
  python3 "$PROJ/scripts/plot_results.py" "$OUT/reproduction/raw" "$OUT/analysis/reproduction" --sweep reproduction
  python3 "$PROJ/scripts/plot_results.py" "$OUT/extension/raw"    "$OUT/analysis/extension"    --sweep extension
}

case "$STAGE" in
  build) do_build ;;
  validate|reproduction|extension)
    [ -x "$BIN" ] || { echo "no binary at $BIN; run 'build' first"; exit 2; } ;;&
  validate) do_validate ;;
  reproduction) do_reproduction ;;
  extension) do_extension ;;
  analyse) do_analyse ;;
  *) echo "unknown stage $STAGE"; exit 1 ;;
esac
