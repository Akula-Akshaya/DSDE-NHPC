# Reproduction and Extension Design (DSDE, PPoPP 2010)

Written for: the project team and the course reviewer. Status: **design only. Nothing in this document has been measured.** Sweeps are prepared and not submitted; each needs explicit user approval.

Tags: **[P]** = claim or setup from Hoefler, Siebert, Lumsdaine (PPoPP 2010), see `original_paper_analysis.md`. **[A]** = our analytical estimate. **[M]** = measured on the cluster (none yet).

## 1. Blocking status

- Cluster execution is blocked: PBS server rejects `resources_used_update.cpupercent` in job obituaries, so every job is held after 21 failed starts (see `docs/research_progress.md`, Phase 0). No cluster result exists.
- Nothing below is evidence until the sweeps run on the cluster through PBS.

## 2. Paper methodology [P]

- Microbenchmark (paper §4.3): random out-neighbours, **k = 6** on every system, message sizes random **1–1024 B**, **1000 rounds**, reported as accumulated time, Mersenne Twister RNG.
- The paper compares PEX, PCX, RSX and NBX; the BlueGene/P and Cray XT runs go to 8,192–16,384 processes. PEX could not run above 2,048 processes on Intrepid (memory).
- Unreproduced claims: the 5.6×, 3.8× and 28.9× speedups (baselines not named in the text we read), and the 15.8×/14.1× PCX comparison at 2,048 processes. We do not claim any of them.

## 3. Part 1: reproduction methodology

### 3.1 What is compared
PEX, PCX, RSX, NBX as implemented in `src/` (audited in `implementation_audit.md`; no protocol bug found by reading).

### 3.2 Workload
| Item | Setting | Source |
|---|---|---|
| Out-degree | k = 6, uniform (d = 0) | [P] k = 6; uniform because the paper's microbenchmark has static k |
| Effective k | k = 6 at every P; P = 4 removed so k = 6 ≤ P−1 always holds | the benchmark now exits with an error if k is outside 1…P−1 (no silent clamp) |
| Message size | **m = 512 B fixed** | [P] random 1–1024 B; fixed mean used (deviation D1) |
| Neighbour lists | `gen_neighbours`, seed 12345 + rep·P | same lists for all four protocols in each rep |
| Rounds | **1000 timed reps**, 5 warm-ups (untimed) | [P] 1000 rounds; warm-ups added for stable state |
| Validation | one `-v` run per P before timing (gate) | correctness is a precondition for timing |

### 3.3 Process counts and placement
- **P ∈ {8, 16, 32, 64}** (P = 4 removed so that k = 6 is valid at every point). Job: `select=4:ncpus=16:mpiprocs=16`, `place=scatter:excl`, 4 exclusive nodes.
- P ≤ 16 fills node 1 only (shared memory). P = 32 spans nodes 1–2 and P = 64 spans nodes 1–4 (network).
- Limitation: P and transport are confounded (node count rises with P). A placement check (P=16 over two nodes) is open issue O12.
- The paper's largest points (8,192+ processes) are out of reach here. We make no scaling claim beyond P = 64.

### 3.4 Metric and statistics
- Per round, time = max over ranks of protocol time (`MPI_Reduce MAX`), as printed by `benchmark`. Summing 1000 rounds gives the paper's "accumulated time".
- Per point: median, quartiles, and bootstrap 95% CI of the median (2,000 resamples over reps, fixed seed), computed by `scripts/plot_results.py` into `stats.csv`.
- Protocol comparison: paired differences per rep (identical neighbour list), reported as protocol − NBX with a bootstrap 95% CI, into `paired.csv`.

### 3.5 Result collection
- Script: `experiments/sweep_reproduction.pbs`. Output: `results/reproduction/<jobid>/raw/repro_P<P>_k6_m512_d0.0.csv` (one header per file, as `parse_results.py` requires), `gate/` (validation, not timing), `manifest.txt` (binary MD5, gate results, row counts; expect 4000 rows per P), `env.txt` (node list, MPI version).
- Analysis: `python3 scripts/plot_results.py <raw_dir> <out_dir> --sweep reproduction` on cluster output. It refuses to run unless the raw data match the design exactly (every configuration, protocol and repetition present once, nothing outside the design).
- Manifest: `binary_md5` (checksum of the benchmark binary) and `reproduction_complete 1` (written only when every timed run finished with rc=0 and 4000 rows). The extension job checks both.

### 3.6 Reproduction deviations (state in the paper)
- **D1** Fixed m = 512 B instead of random 1–1024 B.
- **D5** Time reported per round, not accumulated; the paper's accumulated figure is recovered by summing.
- Machine: Intel MPI 2018 on an 8-node PBS cluster (compute00–07, 20 or 40 cores per node; we use 16 per node), not BlueGene/P, Cray XT or Myrinet.
- Scale: P ≤ 64 instead of up to 16,384.
- RSX uses two fences per round (D3). Receive buffers are no longer allocated in the timed region (see §8).

### 3.7 Theoretical expectation (what the reproduction must show or refute)
From `mapping_and_cost_model.md`:
- PEX and PCX grow with P (dense metadata: Alltoall, Reduce_scatter).
- RSX and NBX grow slowly (log P).
- At P ≤ 32 constant overheads may dominate the asymptotics (hypothesis H1). The reproduction is judged on whether the **ordering** agrees with the paper, not on the paper's absolute speedups.

## 4. Part 2: extension design

### 4.1 Factors and levels
| Factor | Levels | Meaning |
|---|---|---|
| Out-degree skew | **uniform** d = 0.0; **moderate** d = 0.5; **high** d = 1.0 | Zipf-like weights on sender out-degree (`compute_degree_vector`) |
| Message size | **small** 64 B; **medium** 4096 B; **large** 262144 B (256 KiB) | fixed per run |
| Process count | P = 32 (2 × 16 cores, exclusive) | single P so the grid is one job |
| Mean out-degree | k = 2 | see 4.2 |

Full 3 × 3 factorial: 9 configurations × 4 protocols. The interaction (skew × size) is read from the grid.

### 4.2 Why k = 2 and not the paper's k = 6
The generator caps out-degree at P−1 = 31. If the top rank reaches 31 the level is saturated and the next level up looks the same at that rank. Analytic estimate **[A]** for the top rank: kmax ≈ k·P / Σ_{j≤P} j^(−d).

| (P, k) | d = 0.5 | d = 1.0 | d = 2.0 |
|---|---|---|---|
| (32, 6) | ≈ 19 | ≈ 47 → **saturated** | saturated |
| (32, 2) | ≈ 6 | ≈ 16 | ≈ 40 → **saturated** |

So k = 6 supports only one skewed level at P = 32, while k = 2 gives uniform / moderate / high (0 / ~6 / ~16). These are approximations; the cluster `design_check` gives exact values and aborts the sweep if any skewed level reaches P−1.

**Consequence for the claims:** the extension uses mean k = 2, the reproduction uses the paper's k = 6. The two are different workloads and must not be pooled.

### 4.3 Message sizes
- 64 B: latency-dominated.
- 4096 B: intermediate.
- 262144 B: bandwidth-dominated; likely above the eager/rendezvous switch in Intel MPI. The switch point is unknown and is recorded in the report as a limitation, not assumed.

### 4.4 Skew reaches the sender only
Measured on the generator (local audit, earlier session; to be re-confirmed by `design_check` on the cluster): at P = 32, k = 4, the maximum in-degree stays near 7–11 across d = 0 … 3. Skew is on **out-degree**, not receive-side load. The extension therefore tests sender-side imbalance only. Receiver-side skew (popular destinations) is not in this design (D7).

### 4.5 Sweep and statistics
- Script: `experiments/sweep_extension.pbs`. Guard 0: requires `REPRO_JOBID`, a completed reproduction manifest and a matching binary MD5; it runs that reproduction's frozen binary and does not rebuild. Guard 1: `tests/design_check.c` (exits 3 before any MPI run if a skewed level saturates or sums are wrong). Guard 2: a `-v` gate per configuration. Submit with `qsub -v REPRO_JOBID=<id> -W depend=afterok:<id>`.
- Timed: 200 reps, 5 warm-ups per configuration, same neighbour lists across protocols.
- Output: `results/extension/<jobid>/raw/ext_P32_k2_m<m>_d<d>.csv` (one header per file), `design_check.csv`, `gate/`, `manifest.txt` (expect 800 rows per configuration).
- Per point: median and IQR over 200 reps, bootstrap 95% CI of the median, paired protocol differences per rep, CV per point.

### 4.6 Predictions (falsifiable, from `mapping_and_cost_model.md` H2, H3)
- **H2:** as d rises, NBX and RSX time rises (they depend on k_max). PCX is nearly flat in d because its dependence is on s_max, which the generator does not change. *Refuted if* PCX's slope vs d has a 95% CI excluding zero, or NBX's slope has a CI that includes zero.
- **H3:** the protocol ordering changes with m at a size set by the link gap G. *Refuted if* the ordering is identical across the three sizes.

### 4.7 Figures (answer one question each)
| Figure | Question | Source |
|---|---|---|
| Reproduction scaling | Do the orderings match the paper at P = 4–32? | `repro_*.csv`, `plot_scaling` |
| Skew × protocol | Does time rise with d for NBX and RSX, and not for PCX (H2)? | `ext_*.csv`, `plot_irregularity` |
| Size × protocol | Where does the ordering change with m (H3)? | `ext_*.csv`, `plot_msgsize` |

Figures are produced by `scripts/plot_results.py`: `reproduction_scaling.pdf` (reproduction), `extension_skew.pdf` and `extension_size.pdf` (extension, one panel per message size and per skew level respectively). The skew × size interaction is read from the panels; no separate heatmap is produced. The script has not been run on any output (O9).

## 5. Threats to validity (recorded up front)
1. Placement confound (O12): P ≤ 16 intra-node, P = 32 and 64 spread over more nodes. A scaling slope mixes process count with node count and is not attributed to P alone. Protocol comparisons within one P share one placement and are not affected.
2. Receive buffers are preallocated (§8), but the send-side payload and request arrays are still allocated before timing; any remaining allocation effect is the same for all protocols.
3. RSX relies on the MPI RMA memory model for the local counter reset (O10).
4. NBX's completion relies on Intel MPI 2018 `MPI_Issend` handshake semantics (O5).
5. Intel MPI 2018 is not the paper's MPI; RMA behaviour may differ (O3).
6. Sender-side skew only (D7).
7. Only one seed (12345) per configuration. Robustness across seeds is not tested.
8. Shared cluster: `place=scatter:excl` removes other jobs from our nodes but not from the network or filesystem.

## 6. Decisions (user, 2026-12-10)
1. Validation (`validate_matrix.pbs`) runs first, once PBS can start jobs.
2. Reproduction sweep next. The extension sweep refuses to run unless a reproduction run has completed (checked in the job; writes `results/extension_blocked_<jobid>.txt` otherwise).
3. P = 64 is included in the reproduction.
4. Exclusive placement for all measurement jobs (`place=scatter:excl`; validation uses `place=excl`).
5. P = 4 removed; no silent k clamp (the benchmark now errors on k outside 1…P−1).
6. Paper PDF unchanged.
7. Nothing is submitted until PBS works and the user explicitly approves each run.

## 8. Methodology changes (2026-12-10, review fixes; not yet compiled or run)

1. **Interleaved protocol order.** Before: all repetitions of PEX, then PCX, RSX, NBX. Now: each repetition generates one neighbour list and runs the four protocols on it, starting from protocol `rep mod 4`. Machine drift is spread across protocols. Output format and row counts are unchanged (4 rows per repetition).
2. **Receive storage preallocated.** `RecvList` preallocates P−1 receive slots (the maximum in-degree) before timing; the four protocols receive into them. PEX's request and pointer arrays are also allocated before timing. Timed regions contain only protocol communication and waits.
3. **No silent k clamp.** Out-of-range k is an error (carried over from the previous change).
4. **Statistics implemented.** Bootstrap CIs and paired differences are in `scripts/plot_results.py`; the design claims in §3.4 and §4.5 now refer to that code.
5. **Strict extension dependency.** The extension runs the reproduction's frozen binary after an MD5 check.

Required cluster validation before any data is used: the `-v` gate and `validate_matrix.pbs` must pass on the interleaved, preallocated code (the gates run the same code path). These changes are not yet compiled.
