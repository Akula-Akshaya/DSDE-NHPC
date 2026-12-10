# DSDE Project — README
## Scalable Communication Protocols for Dynamic Sparse Data Exchange
### Reproduction & Extension of Hoefler, Siebert, Lumsdaine (PPoPP 2010)

---

## Project Location on Cluster
```
/home/student4/BT2024215/DSDE_Project/
```

## Directory Structure
```
├── src/            C implementations of PEX, PCX, RSX, NBX + benchmark harness
├── scripts/        PBS job scripts and Python analysis tools
├── results/raw/    Raw CSV output from cluster runs
├── plots/          Generated figures
└── report/         LaTeX report (Stage 4)
```

## Quick Start (on cluster)

```bash
# 1. Load Intel MPI
source /opt/intel/impi/2018.2.199/bin64/mpivars.sh intel64

# 2. Build
cd /home/student4/BT2024215/DSDE_Project/src
make

# 3. Test locally on login node with tiny config (2 processes — OK for quick test)
mpirun -n 2 ./benchmark -k 1 -m 64 -d 0 -r 3 -v

# 4. Dry-run the sweep script (review before submitting any jobs)
cd /home/student4/BT2024215/DSDE_Project/scripts
bash run_all.sh --dry-run

# 5. After user approves: uncomment qsub in run_all.sh and re-run

# 6. After jobs complete: aggregate results
python3 parse_results.py ../results/raw/ ../results/all_results.csv

# 7. Generate plots
python3 plot_results.py ../results/raw/ ../plots/
```

## Algorithms

| Name | Key MPI calls | Time | Space |
|------|--------------|------|-------|
| PEX | `MPI_Alltoall` | Θ(P) | Θ(P) |
| PCX | `MPI_Reduce_scatter` | Θ(P) | Θ(P) |
| RSX | `MPI_Accumulate`, `MPI_Win_fence` | Θ(log P) | Θ(1) |
| NBX | `MPI_Ibarrier`, `MPI_Issend`, `MPI_Iprobe` | Θ(log P) | Θ(1) |

## Research Extension Variables

- **P**: 4, 8, 16, 32 processes
- **k**: 1, 2, 4, 8, 16 (neighbourhood size)
- **m**: 1 B, 64 B, 512 B, 4 KB, 64 KB (message size)
- **d**: 0.0, 1.5, 3.0 (Pareto shape; 0 = uniform random)

## Important Notes

- **Never submit PBS jobs without explicit user approval.**
- All paths are restricted to `/home/student4/BT2024215/DSDE_Project/`.
- Intel MPI 2018 fully supports `MPI_Ibarrier` (MPI-3.1).
