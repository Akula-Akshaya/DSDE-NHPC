#!/bin/bash
# Local correctness matrix for DSDE benchmark (WSL, OpenMPI). Not a timing run.
cd /tmp/dsde_local/src || exit 1
LOG=/tmp/dsde_local/correctness.log
: > "$LOG"
pass=0; fail=0; total=0
for P in 2 3 4 5 8; do
  for k in 1 2 $((P-1)); do
    for d in 0 1.5 3.0; do
      for m in 1 64 4096; do
        total=$((total+1))
        out=$(timeout 120 mpirun --oversubscribe -np $P ./benchmark -k $k -m $m -d $d -r 2 -w 1 -v 2>&1)
        rc=$?
        {
          echo "=== P=$P k=$k d=$d m=$m rc=$rc"
          echo "$out"
        } >> "$LOG"
        ok_count=$(echo "$out" | grep -c "Validation OK")
        bad=$(echo "$out" | grep -c -E "VALIDATION (FAILED|ERROR)")
        if [ $rc -eq 0 ] && [ "$bad" -eq 0 ] && [ "$ok_count" -eq 8 ]; then
          pass=$((pass+1))
        else
          fail=$((fail+1))
          echo "FAIL: P=$P k=$k d=$d m=$m rc=$rc ok=$ok_count bad=$bad"
        fi
      done
    done
  done
done
echo "total=$total pass=$pass fail=$fail"
