#!/bin/bash
# run_all.sh — Generate and (optionally) submit PBS jobs for the full sweep
#
# Usage:  bash run_all.sh [--dry-run]
#
# IMPORTANT: Review the parameter arrays below before submitting.
# DO NOT submit without user approval.
#
# This script is designed to be run ON THE CLUSTER inside:
#   /home/student4/BT2024215/DSDE_Project/scripts/

PROJECT=/home/student4/BT2024215/DSDE_Project
SCRIPTS=$PROJECT/scripts
RESULTS=$PROJECT/results/raw

mkdir -p "$RESULTS"

DRY_RUN=0
if [[ "$1" == "--dry-run" ]]; then
    DRY_RUN=1
    echo "[DRY RUN] Will only print qsub commands, not submit."
fi

# ===================================================================
# Parameter sweep configuration
# ===================================================================

# Process counts (total MPI ranks = NODES * PPN)
# Our cluster: 4 cores/node. Use 1-4 nodes.
declare -a P_VALS=(4 8 16 32)
PPN=4   # processes per node (matches paper: 4 per node)

# Neighbourhood sizes
declare -a K_VALS=(1 2 4 8 16)

# Message sizes (bytes)
declare -a M_VALS=(1 64 512 4096 65536)

# Irregularity (0=uniform, 1.5=moderate power-law, 3.0=heavy-tail)
declare -a D_VALS=(0.0 1.5 3.0)

REPS=10   # repetitions per configuration

# ===================================================================
# Generate jobs
# ===================================================================
NJOBS=0

for NP in "${P_VALS[@]}"; do
    NODES=$(( (NP + PPN - 1) / PPN ))
    for K in "${K_VALS[@]}"; do
        # Skip if k >= P (nonsensical)
        if (( K >= NP )); then continue; fi
        for M in "${M_VALS[@]}"; do
            for D in "${D_VALS[@]}"; do

                JOB_NAME="dsde_${NP}p_k${K}_m${M}_d${D}"
                OUTFILE="$RESULTS/out_${NP}p_k${K}_m${M}_d${D}.csv"

                # Write per-job PBS script
                PBS_SCRIPT="$SCRIPTS/jobs/${JOB_NAME}.pbs"
                mkdir -p "$SCRIPTS/jobs"

                cat > "$PBS_SCRIPT" << PBSEOF
#!/bin/bash
#PBS -N $JOB_NAME
#PBS -l nodes=${NODES}:ppn=${PPN}
#PBS -l walltime=00:20:00
#PBS -o $RESULTS/${JOB_NAME}.out
#PBS -e $RESULTS/${JOB_NAME}.err

source /opt/intel/impi/2018.2.199/bin64/mpivars.sh intel64
cd $PROJECT/src
mpirun -n $NP ./benchmark -k $K -m $M -d $D -r $REPS -s 42 >> $OUTFILE
PBSEOF

                NJOBS=$((NJOBS + 1))

                if [[ $DRY_RUN -eq 1 ]]; then
                    echo "[DRY RUN] qsub $PBS_SCRIPT"
                fi
                # Actual submission: uncomment ONLY after user approval
                # qsub "$PBS_SCRIPT"

            done
        done
    done
done

echo "Total jobs generated: $NJOBS (in $SCRIPTS/jobs/)"
echo "To submit: replace '# qsub' line with 'qsub' and re-run."
