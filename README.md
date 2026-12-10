# DSDE Project -- README
## Scalable Communication Protocols for Dynamic Sparse Data Exchange
### Reproduction & Extension of Hoefler, Siebert, Lumsdaine (PPoPP 2010)

---

## Project Location on Cluster
```
/home/student4/BT2024215/DSDE_Project/
```

## Directory Structure
```
├── backup_orig/    Original pre-audit source/script backups
├── docs/           Technical audit (implementation_audit.md)
├── src/            C implementations of PEX, PCX, RSX, NBX + benchmark harness
├── scripts/        PBS job scripts and Python analysis tools
├── results/raw/    Raw CSV output from cluster runs
├── plots/          Generated figures
└── report/         LaTeX report (Stage 4)
```

## Quick Start (on cluster, after user approval)

```bash
# 1. Load Intel MPI
source /opt/intel/impi/2018.2.199/bin64/mpivars.sh intel64

# 2. Build
cd /home/student4/BT2024215/DSDE_Project/src
make

# 3. Validate correctness (counts, sizes, sources, payload bytes)
mpirun -n 4 ./benchmark -k 2 -m 64 -d 0 -r 3 -w 1 -v

# 4. Dry-run the sweep script (verify node/ppn/queue settings first)
cd /home/student4/BT2024215/DSDE_Project/scripts
bash run_all.sh --dry-run

# 5. After jobs complete: aggregate results
python3 parse_results.py ../results/raw/ ../results/all_results.csv

# 6. Generate plots
python3 plot_results.py ../results/raw/ ../plots/
```

## Algorithms

| Name | Key MPI calls | Time | Space |
|------|--------------|------|-------|
| PEX | `MPI_Alltoall`, `MPI_Irecv`, `MPI_Isend` | Θ(P) | Θ(P) |
| PCX | `MPI_Reduce_scatter`, `MPI_Isend`, `MPI_Probe` | Θ(P) | Θ(P) |
| RSX | `MPI_Accumulate`, `MPI_Win_fence`, `MPI_Isend`, `MPI_Probe` | Θ(log P) | Θ(1) |
| NBX | `MPI_Issend`, `MPI_Iprobe`, `MPI_Ibarrier` | Θ(log P) | Θ(1) |

## Research Extension Variables

- **P**: Process counts (to be finalized from verified cluster node/core limits)
- **k**: 1, 2, 4, 8, 16 (target mean out-degree, `1 <= k <= P - 1`)
- **m**: 1 B, 64 B, 512 B, 4 KB, 64 KB (message size)
- **d**: `0.0` (uniform), `1.0`, `2.0`, `3.0` (Zipf power-law exponent; total volume `P * k` preserved)

## Important Notes

- **Never submit PBS jobs without explicit user approval.**
- All paths on the cluster are restricted to `/home/student4/BT2024215/DSDE_Project/`.
- Intel MPI 2018 Update 2 supports `MPI_Ibarrier` (MPI-3.1).
