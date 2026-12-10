#!/bin/bash
# run_all.sh -- Generate (and dry-run) PBS job scripts grouped by process count P
#
# Usage:  bash run_all.sh [--dry-run]
#
# IMPORTANT:
#   1. Node count, PPN, queue, and Intel MPI path below MUST be verified
#      against the cluster's actual configuration before submitting.
#   2. Grouping (K, M, D) inside one PBS job per P avoids flooding the queue.
#   3. DO NOT submit without explicit user approval.

set -euo pipefail

PROJECT="/home/student4/BT2024215/DSDE_Project"
SCRIPTS="$PROJECT/scripts"
RESULTS="$PROJECT/results/raw"

mkdir -p "$RESULTS" "$SCRIPTS/jobs"

DRY_RUN=1
if [[ "${1:-}" == "--dry-run" ]]; then
    DRY_RUN=1
fi
echo "[DRY RUN] Generating PBS scripts only (no qsub calls will be executed)."

# ===================================================================
# Unverified placeholders -- update ONLY after inspecting cluster limits
# ===================================================================
declare -a P_VALS=(4 8 16)
PPN=4
MPIVARS="/opt/intel/impi/2018.2.199/bin64/mpivars.sh"

declare -a K_VALS=(1 2 4 8 16)
declare -a M_VALS=(1 64 512 4096 65536)
declare -a D_VALS=(0.0 1.0 2.0 3.0)

REPS=10
WARMUPS=1
NJOBS=0

for NP in "${P_VALS[@]}"; do
    NODES=$(( (NP + PPN - 1) / PPN ))
    JOB_NAME="dsde_${NP}p"
    PBS_SCRIPT="$SCRIPTS/jobs/${JOB_NAME}.pbs"

    cat > "$PBS_SCRIPT" << PBSEOF
#!/bin/bash
#PBS -N $JOB_NAME
#PBS -l nodes=${NODES}:ppn=${PPN}
#PBS -l walltime=00:30:00
#PBS -o $RESULTS/${JOB_NAME}.out
#PBS -e $RESULTS/${JOB_NAME}.err

set -euo pipefail
source "$MPIVARS" intel64
cd "$PROJECT/src"

PBSEOF

    for K in "${K_VALS[@]}"; do
        if (( K >= NP )); then continue; fi
        for M in "${M_VALS[@]}"; do
            for D in "${D_VALS[@]}"; do
                OUTFILE="$RESULTS/out_${NP}p_k${K}_m${M}_d${D}.csv"
                cat >> "$PBS_SCRIPT" << CMDEOF
mpirun -n $NP ./benchmark -k $K -m $M -d $D -r $REPS -w $WARMUPS -s 42 > "$OUTFILE"
CMDEOF
            done
        done
    done

    NJOBS=$((NJOBS + 1))
    echo "[DRY RUN] Generated $PBS_SCRIPT (nodes=$NODES, ppn=$PPN, np=$NP)"
done

echo "Total grouped PBS scripts generated: $NJOBS (in $SCRIPTS/jobs/)"
echo "Verify cluster resources and request user approval before running qsub."
