# Technical Audit of DSDE Implementation & Research Plan

**Project**: Scalable Communication Protocols for Dynamic Sparse Data Exchange (PPoPP 2010 Reproduction & Extension)  
**Target Environment**: Shared Linux HPC Cluster (`master` / `172.16.201.12`), Intel MPI 2018 Update 2 (MPI-3.1), PBS Scheduler  
**Project Directory**: `/home/student4/BT2024215/DSDE_Project`  
**Audit Date**: 2026-11-29  

---

## Executive Summary

A full line-by-line audit of all generated C sources, build files, PBS/Python scripts, and the research plan revealed **multiple critical bugs** that would invalidate benchmark measurements, produce misleading comparisons, or fail on PBS submission if transferred as-is:

1. **Unfair / Broken Timing in `nbx.c` vs `pex.c`/`pcx.c`/`rsx.c`**:
   - `nbx.c` calls `MPI_Issend` and `make_payload()` **before** `MPI_Barrier` and `t0 = wtime()`, completely excluding send-initiation and payload-fill costs from NBX's measured runtime.
   - `pex.c`, `pcx.c`, and `rsx.c` call `make_payload()` (`malloc` + byte-wise `O(m)` loop) **inside** `[t0, t1]`, inflating their timings relative to `nbx.c`.
2. **Incomplete Correctness Validation (`common.h`)**:
   - `validate()` only compares global `total_sent == total_recv` message counts. It does **not** verify message sizes, sender ranks, or payload contents.
3. **Mathematically Flawed Irregularity Parameter `d` (`common.h`)**:
   - `gen_neighbours()` uses `pareto = k / pow(u, 1.0 / d)`, where `k` is the **minimum** (not the mean), smaller `d` produces *higher* skew (contradicting `plot_results.py` which labels higher `d` as more skewed), and total message volume is **uncontrolled** (much larger for `d > 0` than `d = 0`), confounding irregularity with total traffic.
4. **No Warm-up Round (`benchmark.c`)**:
   - `rep = 0` of `PEX` pays first-use MPI connection/buffer initialization costs, creating ordering bias across protocols.
5. **PBS Script Incompatibility & Unverified Cluster Resources (`run_sweep.pbs`, `run_all.sh`)**:
   - `run_sweep.pbs` uses shell variables (`${NODES}`, `${PPN}`, `${NP}`) inside `#PBS` directives, which PBS does not expand.
   - `run_all.sh` assumes `PPN=4`, `P_VALS=(4 8 16 32)` (up to 8 nodes), and `/opt/intel/impi/2018.2.199/bin64/mpivars.sh` without verifying actual cluster node/core/queue/environment configuration.
   - `run_all.sh` uses `>>` instead of `>`, causing duplicate headers/rows on re-runs.
6. **Plotting Bug (`plot_results.py`)**:
   - `plot_scaling()` references the leftover loop variable `ys` instead of `data["PEX"][1]`, which uses the wrong series or raises `IndexError`.
7. **Inaccuracies & Unsupported Claims in `DSDE_Research_Plan.md`**:
   - Attributes the 28.9× BFS speedup at 8,192 BG/P processes to a comparison vs. PEX, whereas the paper states PEX could not run above 2,048 processes on Intrepid due to memory constraints (the 8,192-process speedup is vs. PCX).
   - Claims `d` is the coefficient of variation and lists a "clustered" pattern not implemented in code.
   - States unverified hypotheses (e.g., `m >= 32 KB` threshold, `O(k_max/k_avg)` bound, `32` as PBS limit) as established expectations.

**Overall Readiness**: **NOT READY for cluster testing** until the corrections below are applied.

---

## Per-File Audit

### 1. `src/nbx.c` (NBX — Nonblocking Consensus)

- **What the implementation does**:
  Allocates `send_reqs` and `send_bufs`, fills payloads and posts `MPI_Issend(..., NBX_TAG, comm, &send_reqs[i])` for all `nl->ndests` destinations, calls `MPI_Barrier(comm)`, records `t0 = wtime()`, then enters a `while (!done)` loop that polls `MPI_Iprobe(MPI_ANY_SOURCE, NBX_TAG, ...)` + `MPI_Recv`, tests each send request with `MPI_Test`, and once all sends complete, calls `MPI_Ibarrier(comm, &barrier_req)` and polls `MPI_Test(&barrier_req, ...)`.
- **Does it correctly implement the paper?**
  - **Partially / No (due to timing placement)**: The event-loop logic (`MPI_Issend` → `while (!done)` with `MPI_Iprobe`/`MPI_Recv` + send completion check → `MPI_Ibarrier` → `MPI_Test`) matches **Algorithm 2 (Section 3.4)** of Hoefler et al. (PPoPP 2010), and satisfies **Consistency Option 4** (synchronous-mode sends guarantee that reception has started before the sender enters `MPI_Ibarrier`).
  - However, placing `MPI_Barrier` *after* `MPI_Issend` violates the benchmark measurement of Algorithm 2, because `MPI_Issend` initiation (`k * o`) and potential eager/rendezvous progress during the barrier happen *before* `t0`.
- **Identified bugs or risks**:
  1. **Critical Timing & Synchronization Bug (Lines 42–59)**: `MPI_Issend` and `make_payload()` are executed *before* `MPI_Barrier(comm)` and `t0 = wtime()`. The comment on lines 54–59 falsely claims the sends are a warm-up and are re-issued inside the timed section. Because of this, NBX's measured time excludes `MPI_Issend` posting overhead and allows handshakes to progress during `MPI_Barrier`.
  2. **Zero-destination UB (`malloc(0)` / `calloc(0)`) (Lines 38–40, 67)**: When `nl->ndests == 0`, `malloc(0)` and `calloc(0, ...)` are called (implementation-defined return value).
  3. **Inefficient Send Completion Polling (Lines 86–98)**: Loops over `nl->ndests` calling `MPI_Test` individually instead of `MPI_Testall(nl->ndests, send_reqs, &sends_done, MPI_STATUSES_IGNORE)`.
  4. **Unchecked `malloc` in Receive Path (Line 78)**: `rbuf` is not checked for `NULL`.
  5. **Tag Collision Risk Across Unsynchronized Calls**: Uses fixed `NBX_TAG = 42`. Safe here because `benchmark.c` barriers between calls and `MPI_Ibarrier` ensures all sends are matched, but using a per-round tag or `MPI_Comm_dup` is cleaner.
- **Required corrections**:
  1. Pre-allocate and fill `send_bufs` *before* `MPI_Barrier(comm)`.
  2. Move `MPI_Issend` loop *after* `t0 = wtime()` so the entire NBX algorithm (Algorithm 2 lines 1–15) is timed fairly.
  3. Guard `nl->ndests == 0` with `(nl->ndests ? nl->ndests : 1)` and skip `MPI_Testall` when `nl->ndests == 0`.
  4. Replace the per-request `MPI_Test` loop with `MPI_Testall` (or `MPI_Testsome`).
  5. Remove the false "warm-up" comment.
- **Ready for cluster testing?**: **No** (critical timing bug must be fixed first).

---

### 2. `src/pex.c` (PEX — Personalized Exchange)

- **What the implementation does**:
  Allocates `sendcounts` (`calloc(size, sizeof(int))`) and `recvcounts`, populates `sendcounts[nl->dests[i]] = msg_size`, calls `MPI_Barrier(comm)`, records `t0 = wtime()`, runs `MPI_Alltoall(sendcounts, 1, MPI_INT, recvcounts, 1, MPI_INT, comm)`, posts `MPI_Irecv` for each rank with `recvcounts[r] > 0`, allocates payloads and posts `MPI_Isend` for each destination in `nl`, calls `MPI_Waitall` on receives and sends, and records `t1 = wtime()`.
- **Does it correctly implement the paper?**
  - **Yes**, matches **Section 3.1** (`MPI_Alltoall` for metadata size exchange, followed by nonblocking receives for nonzero counts and nonblocking sends, waiting for all sends and receives). Space complexity is $\Theta(P)$ and time complexity is $T_{PE}(P) + T_{DT}(P) = \Theta(P)$.
- **Identified bugs or risks**:
  1. **Benchmark Timing Contamination (Line 65)**: `make_payload(rank, nl->dests[i], msg_size)` is called *inside* `[t0, t1]`, adding CPU `malloc` + `O(m)` fill time to communication time.
  2. **Assumes Unique Destinations (Line 29)**: `sendcounts[nl->dests[i]] = msg_size` overwrites rather than sums if `nl->dests` ever contained duplicates. (`gen_neighbours` produces unique destinations, so safe for the current generator, but should be documented or guarded).
- **Required corrections**:
  1. Pre-allocate and fill `send_bufs` *before* `MPI_Barrier(comm)` so only communication and receive-buffer allocation are timed.
  2. Document or assert destination uniqueness in `nl->dests`.
- **Ready for cluster testing?**: **No** (timing contamination must be fixed for fair comparison with NBX).

---

### 3. `src/pcx.c` (PCX — Personalized Census)

- **What the implementation does**:
  Allocates `sendvec` (`size` ints, `1` at `nl->dests[i]`) and `recvcounts_rs` (`1` per rank), calls `MPI_Barrier(comm)`, records `t0 = wtime()`, runs `MPI_Reduce_scatter(sendvec, &my_incoming_count, recvcounts_rs, MPI_INT, MPI_SUM, comm)`, allocates payloads and posts `MPI_Isend` for all `nl->ndests`, loops `my_incoming_count` times calling blocking `MPI_Probe(MPI_ANY_SOURCE, PCX_TAG, ...)` + `MPI_Recv`, calls `MPI_Waitall` on sends, and records `t1 = wtime()`.
- **Does it correctly implement the paper?**
  - **Yes**, matches **Algorithm 1 (Section 3.2)** (`MPI_Reduce_scatter` to compute $s_i$, followed by nonblocking sends and $s_i$ iterations of wildcard `MPI_Probe` + allocate + `MPI_Recv`). Space complexity is $\Theta(P)$ and time complexity is $T_{RS}(P) + T_{DT}(P) = \Theta(P)$.
- **Identified bugs or risks**:
  1. **Benchmark Timing Contamination (Line 52)**: `make_payload()` is called *inside* `[t0, t1]`.
  2. **Dead Code / Compiler Warning (Lines 28, 75)**: `recvcnt_per_rank` is allocated and freed without ever being used (`-Wall` will warn).
  3. **Assumes Unique Destinations (Line 30)**: `sendvec[nl->dests[i]] = 1` assumes no duplicate destinations in `nl->dests`.
- **Required corrections**:
  1. Move `make_payload()` before `MPI_Barrier(comm)`.
  2. Remove unused `recvcnt_per_rank`.
- **Ready for cluster testing?**: **No** (timing contamination must be fixed first).

---

### 4. `src/rsx.c` (RSX — Remote Summation)

- **What the implementation does**:
  Creates an `MPI_Win` exposing `int my_count = 0`, calls `MPI_Barrier(comm)`, records `t0 = wtime()`, opens an RMA epoch with `MPI_Win_fence(MPI_MODE_NOPRECEDE, win)`, issues `MPI_Accumulate(&one, 1, MPI_INT, nl->dests[i], 0, 1, MPI_INT, MPI_SUM, win)` for each destination, closes the epoch with `MPI_Win_fence(MPI_MODE_NOSUCCEED, win)`, allocates payloads and posts `MPI_Isend` for all `nl->ndests`, loops `my_count` times calling `MPI_Probe(MPI_ANY_SOURCE, RSX_TAG, ...)` + `MPI_Recv`, calls `MPI_Waitall` on sends, records `t1 = wtime()`, and calls `MPI_Win_free(&win)`.
- **Does it correctly implement the paper?**
  - **Yes**, matches **Section 3.3** (`MPI_Accumulate` into a target counter + `MPI_Win_fence`, followed by nonblocking sends and `my_count` wildcard probes/receives). Space complexity is $\Theta(1)$ and time complexity is $L + k \cdot o + T_{BC}(P) + T_{DT}(P) = \Theta(\log P)$.
  - Note on window lifecycle: `MPI_Win_create` and `MPI_Win_free` are outside `[t0, t1]`, which models an iterative BSP application where the window is allocated once and reused across communication rounds. This should be explicitly documented in the report.
- **Identified bugs or risks**:
  1. **Benchmark Timing Contamination (Line 57)**: `make_payload()` is called *inside* `[t0, t1]`.
  2. **RMA Compatibility Risk**: The original paper noted RMA deadlocks on BlueGene/P and poor RMA performance on Cray XT-4. Must be tested on Intel MPI 2018 (via PBS) to verify stability, while preserving RSX in the codebase.
- **Required corrections**:
  1. Move `make_payload()` before `MPI_Barrier(comm)`.
  2. Document that `MPI_Win_create`/`MPI_Win_free` are amortized outside `[t0, t1]` (or add a flag if per-call window setup is ever studied).
- **Ready for cluster testing?**: **No** (timing contamination must be fixed first).

---

### 5. `src/common.h` (Utilities, Pattern Generator, Validation)

- **What the implementation does**:
  Provides `wtime()`, `NeighbourList`, `gen_neighbours(me, P, k, d, seed)`, `RecvList` dynamic array, `validate(local_sent, local_recv, comm)`, and `make_payload(src, dst, msg_size)`.
- **Identified bugs or risks**:
  1. **Insufficient Validation (Lines 107–120)**: `validate()` only checks `total_sent == total_recv` via `MPI_Reduce`. It does **not** verify:
     - Each received message's `size == msg_size`.
     - Each received message's payload bytes against `make_payload(msg.src, rank, msg_size)` (e.g., data corruption, truncation, or wrong-source matching would go undetected).
     - Exact sender-receiver matching (e.g., whether every rank received the exact set of senders that targeted it).
  2. **Flawed Irregularity Parameter `d` (Lines 42–51)**:
     - Uses `double pareto = (double)k / pow(u, 1.0 / d);`. Since $u \in (0, 1]$, $u^{-1/d} \ge 1$, so `actual_k >= k` almost always (clamped to `P - 1`). Thus `k` is the **minimum**, not the mean!
     - **Inverted Skew**: Smaller `d` (e.g., `1.5`) produces heavier tails than larger `d` (e.g., `3.0`), directly contradicting `plot_results.py` line 150 (`"0=uniform, higher=more skewed"`).
     - **Uncontrolled Communication Volume**: Total messages sent across all processes is $\gg P \cdot k$ when `d > 0`, confounding irregularity with total traffic volume.
     - **Contradicts `DSDE_Research_Plan.md`**: The plan claimed `d` is the coefficient of variation, whereas `common.h` uses a Pareto exponent.
  3. **POSIX RNG Portability**: `srand48`/`drand48` require `_XOPEN_SOURCE` under strict `-std=c99`/`c11`. Using a self-contained deterministic 64-bit PRNG (e.g., `splitmix64` + `xorshift64*`) is completely portable and avoids implicit-declaration warnings.
  4. **Edge Case `P == 1`**: If `P == 1`, `pool = malloc(0)` is called on line 58.
- **Required corrections**:
  1. **Upgrade `validate()`** to verify for every `RecvMsg` in `RecvList`:
     - `msg.size == expected_msg_size`
     - `msg.src` is in `[0, P-1]` and `msg.src != rank`
     - Every byte `msg.buf[i] == (char)((msg.src + rank + i) & 0xFF)`
     - Global sum of valid received messages equals global sum of sent messages (and optionally per-rank in-degree verification via `MPI_Allreduce` with `MPI_SUM` during validation mode).
  2. **Redefine `d` mathematically and control total volume**:
     - Define `d >= 0.0` unambiguously (e.g., `d = 0.0` is uniform out-degree $k_i = k$ for all ranks; `d > 0.0` generates skewed out-degrees $k_i \in [1, P-1]$ using a Zipf/power-law or lognormal/Pareto weight vector **normalized/rescaled across all $P$ ranks so that $\sum_{i=0}^{P-1} k_i = P \cdot k$** and mean out-degree $\bar{k} = k$!).
     - Ensure higher `d` monotonically increases the coefficient of variation $\text{CV}(k_{\text{out}}) = \sigma / \mu$!
     - Log/print the actual achieved $\bar{k}$, $k_{\max}$, and $\text{CV}(k_{\text{out}})$ for each `(P, k, d)`.
  3. Replace `srand48`/`drand48` with a portable deterministic 64-bit PRNG.
- **Ready for cluster testing?**: **No** (validation and `d` definition must be fixed first).

---

### 6. `src/benchmark.c` (Benchmark Harness)

- **What the implementation does**:
  Parses `-k`, `-m`, `-d`, `-r`, `-v`, `-s`; clamps `k` to `[1, size-1]`; runs `PEX`, `PCX`, `RSX`, `NBX` in sequence for `reps` repetitions each, using `seed + (long)rep * size` so all 4 protocols receive the same `NeighbourList` per repetition; reports `MPI_MAX` time across ranks as CSV.
- **Does it compare all protocols on identical communication patterns?**
  - **Yes**: For each `rep`, `gen_neighbours(rank, size, k, d, seed + (long)rep * size)` produces the exact same `NeighbourList` for `PEX`, `PCX`, `RSX`, and `NBX`.
- **Identified bugs or risks**:
  1. **Missing Warm-up Round**: No warm-up call is executed before `rep = 0`. In Intel MPI, the first protocol (`PEX`) and first repetition pay lazy connection establishment and collective initialization costs (the paper explicitly uses a warm-up round in Section 5.1.1).
  2. **Edge Case `size < 2`**: If `size == 1`, `k` is clamped to `0` (`k > size - 1`), causing `malloc(0)` in `gen_neighbours`.
  3. **Pass `msg_size` to `validate()`**: Once `validate()` checks payload bytes, `benchmark.c` / protocol functions must pass `msg_size` to `validate()`.
- **Required corrections**:
  1. Add a 1-iteration (or configurable `-w`) warm-up round for each protocol before the timed loop.
  2. Abort cleanly if `size < 2` (DSDE requires at least 2 processes).
- **Ready for cluster testing?**: **No** (warm-up and `common.h` fixes needed).

---

### 7. `src/Makefile`

- **What the implementation does**:
  Compiles `benchmark.c pex.c pcx.c rsx.c nbx.c` with `mpicc -O2 -Wall -g -lm`.
- **Identified bugs or risks**:
  - `-lm` is included in `CFLAGS` as well as at the end of the link command. Minor cleanup: put `-lm` only in `LDFLAGS`/`LDLIBS`.
  - No `-std=c99` / `-std=gnu99` specified; works with GCC/ICC defaults, but with portable PRNG in `common.h` it will compile cleanly under `-Wall -Wextra` with zero warnings.
- **Ready for cluster testing?**: **Yes (after minor cleanup)**.

---

### 8. `scripts/run_sweep.pbs` & `scripts/run_all.sh` (PBS Compatibility)

- **What the implementation does**:
  `run_sweep.pbs` is a template with `#PBS -N dsde_${NP}p_k${K}_m${M}` and `#PBS -l nodes=${NODES}:ppn=${PPN}`. `run_all.sh` generates per-job `.pbs` scripts in `scripts/jobs/` for `P_VALS=(4 8 16 32)`, `PPN=4`, `K_VALS=(1 2 4 8 16)`, `M_VALS=(1 64 512 4096 65536)`, `D_VALS=(0.0 1.5 3.0)` (dry-run by default).
- **Identified bugs or risks**:
  1. **Invalid PBS Syntax in `run_sweep.pbs` (Lines 8–9)**: PBS does **not** expand `${NODES}` or `${PPN}` inside `#PBS` header directives. `run_sweep.pbs` cannot be submitted as-is.
  2. **Unverified Cluster Resource Assumptions**:
     - `run_all.sh` assumes `PPN=4` and up to `NODES=8` (`32` processes), and `DSDE_Research_Plan.md` assumes `nodes=4:ppn=8` (`32` processes). Neither has been verified against the actual cluster's `pbsnodes` / `qstat -q` configuration.
     - Assumes `/opt/intel/impi/2018.2.199/bin64/mpivars.sh` is the exact path on compute nodes, and that `mpirun -n $NP` automatically picks up `$PBS_NODEFILE` (if PBS Torque TM integration is absent, `mpirun -machinefile $PBS_NODEFILE -n $NP` may be required).
     - Previous PBS submission encountered an **account/environment discrepancy** (noted by user) which has not yet been diagnosed.
  3. **Duplicate Output on Re-run (`run_all.sh` Line 74)**: Uses `>> $OUTFILE`, which appends duplicate CSV headers and rows if a job is re-run.
  4. **Sweep Size**: `4 P * <=5 K * 5 M * 3 D` generates ~240 separate PBS jobs, which may exceed per-user PBS queue limits; grouping `(M, D)` sweeps inside fewer PBS jobs (e.g., one job per `P`) is far friendlier to a shared cluster.
- **Required corrections**:
  1. Remove broken `${...}` variables from `run_sweep.pbs` or replace with a clean single-job template that accepts `qsub -v` parameters after cluster node/queue discovery.
  2. Replace hardcoded `PPN=4` / `P_VALS=(4 8 16 32)` with configurable parameters to be set **only after** inspecting actual cluster queue/node limits (with user approval).
  3. Use `>` instead of `>>` for output CSVs, and group sweeps per `P` to avoid flooding the PBS queue.
- **Ready for cluster testing?**: **No** (must inspect cluster PBS/MPI environment first with user approval, and fix `run_sweep.pbs` / `run_all.sh`).

---

### 9. `scripts/parse_results.py` & `scripts/plot_results.py`

- **What the implementation does**:
  `parse_results.py` aggregates `*.csv` files from `results/raw/`, prints median and 95th-percentile times in µs, and optionally writes a combined CSV. `plot_results.py` generates `scaling.pdf`, `kswitch.pdf`, `msgsize.pdf`, and `irregularity.pdf`.
- **Identified bugs or risks**:
  1. **Bug in `plot_results.py` `plot_scaling()` (Lines 90–93)**: Uses leftover loop variable `ys` (from the last iteration of `data.items()`, which is `"RSX"`) instead of `data["PEX"][1][0]` when plotting the `O(P)` reference line. Will plot the wrong curve or raise `IndexError` if `"RSX"` has no data.
  2. **Inverted Label in `plot_results.py` `plot_irregularity()` (Line 150)**: Labels `d` as `"0=uniform, higher=more skewed"`, which must match the corrected `common.h` definition of `d`.
  3. **Hardcoded `P=16` in `plot_kswitch`, `plot_msgsize`, `plot_irregularity`**: If the cluster's available `P` differs, these functions will produce empty plots unless parameterized.
- **Required corrections**:
  1. Fix `data["PEX"][1][0]` in `plot_scaling()`.
  2. Parameterize the target `P` (e.g., use `max(P_vals)` or a CLI flag `--P`).
- **Ready for cluster testing?**: **Needs minor fixes** before plotting results.

---

### 10. `DSDE_Research_Plan.md` & `README.md` (Theoretical Claims & Hypotheses)

- **Verification against PPoPP 2010 Paper**:
  - **Complexity Table**:
    - PEX: Space $\Theta(P)$, Time $\Theta(P)$ (Theorem 1) — **Correct**.
    - PCX: Space $\Theta(P)$, Time $\Theta(P)$ (Theorem 2) — **Correct**.
    - RSX: Space $\Theta(1)$, Time $\Theta(\log P)$ (Theorem 3) — **Correct**.
    - NBX: Space $\Theta(1)$, Time $\Theta(\log P)$ (Theorem 4; worst-case with explicit sync overhead $T'_{NBX}(P) = T_{NBX}(P) + L + k \cdot o$, Eq. 2) — **Correct**.
    - Lower bound: $T_{BC}(P) = \Theta(\log P)$ (Corollary 1) — **Correct**.
  - **Numerical Claim Error (Line 57 of `DSDE_Research_Plan.md`)**:
    - States: *"28.9× speedup on 8192 BG/P cores vs. PEX"*.
    - **Paper (Section 5.1.1, p. 8)**: *"PEX did not run above 2,048 processes because of memory constraints."* Thus, the 28.9× speedup at 8,192 processes on Intrepid is against **PCX**, not PEX.
- **Unsupported Claims / Hypotheses to Correct**:
  1. Line 67: `P: 1, 2, 4, 8, 16, 32 (PBS limit)` — unverified assumption; remove "(PBS limit)" until verified.
  2. Line 70: Lists `clustered` under `d` — not implemented in `common.h`.
  3. Line 72: Claims `d` is the coefficient of variation — false relative to current `common.h` (will be aligned once `common.h` is fixed).
  4. **H1** (*"Expected: confirmed"*): At small $P$ (e.g., $P \le 32$), $\Theta(\log P)$ vs $\Theta(P)$ asymptotic separation may not dominate constant overheads $(L + k \cdot o)$. Must be labeled strictly as a **Hypothesis** without pre-judging the outcome.
  5. **H3** (*"For m >= 32 KB, synchronous-send overhead < 1%"*): `32 KB` is not in the paper (Table 2 reports $s_s = 12\text{ KiB}$ on Intrepid, $132\text{ KiB}$ on Jaguar, $1.5\text{ KiB}$ on Big Red). Must be restated as a hypothesis to empirically determine $s_s$ on our cluster.
  6. **H4** (*"inflate NBX runtime by at most O(k_max/k_avg)..."*): Unsupported theoretical bound not in the paper. Must be restated as a qualitative hypothesis about load-imbalance sensitivity.

---

## Summary of Required Actions Before Any Cluster Operation

1. **Fix `src/common.h`**: Implement full payload + size + source validation; replace `srand48`/`drand48` with portable deterministic PRNG; fix `d` so `d=0` is uniform, `d>0` increases $\text{CV}(k_{\text{out}})$ monotonically, and total message volume $\sum k_i = P \cdot k$ is preserved.
2. **Fix `src/nbx.c`, `src/pex.c`, `src/pcx.c`, `src/rsx.c`**: Pre-allocate and fill `send_bufs` *before* `MPI_Barrier`; move `MPI_Issend` in `nbx.c` *inside* the timed region `[t0, t1]`; use `MPI_Testall` in `nbx.c`; guard `ndests == 0`; remove unused variable in `pcx.c`.
3. **Fix `src/benchmark.c`**: Add a warm-up round per protocol; guard `size < 2`; pass `msg_size` to `validate()`.
4. **Fix `scripts/plot_results.py`**: Fix `data["PEX"][1][0]` bug in `plot_scaling()` and parameterize target `P`.
5. **Update `DSDE_Research_Plan.md`**: Fix 28.9× attribution (vs PCX, not PEX), remove unverified PBS/cluster assumptions, and clearly label/reformulate H1–H4 as empirical hypotheses.
6. **Fix `scripts/run_sweep.pbs` & `scripts/run_all.sh`**: Remove invalid `#PBS` variable expansion and `>>` append; finalize node/ppn/queue/mpivars settings **only after** querying the cluster configuration with user approval.

---

## Second Technical Audit (Post-Correction)

**Date**: 2026-11-29  
**Backups**: Original pre-audit files preserved in `backup_orig/`.

### 1. Timing Boundary Equivalence Across All Four Protocols
- **`pex.c`**, **`pcx.c`**, **`rsx.c`**, and **`nbx.c`** now all follow the exact same timing structure:
  - *Before `MPI_Barrier(comm); t0 = wtime()`*: `recvlist_init`, `send_reqs` / `send_bufs` allocation, `make_payload()` fill, and pre-allocated protocol metadata (`sendcounts`/`recvcounts` in PEX, `sendvec`/`recvcounts_rs` in PCX, `MPI_Win_create` in RSX).
  - *Inside `[t0, t1]`*: Phase 1 metadata exchange + Phase 2 sends/receives/synchronization (for NBX: `MPI_Issend` loop + `MPI_Iprobe`/`MPI_Recv` + `MPI_Testall` + `MPI_Ibarrier`/`MPI_Test` event loop).
  - *After `t1 = wtime()`*: `MPI_Win_free` (RSX), `send_bufs` / `send_reqs` / metadata cleanup, and optional `validate()`.
- **Note on RSX**: `MPI_Win_create` and `MPI_Win_free` remain outside `[t0, t1]` (modeling an amortized persistent RMA window in a BSP loop), which is explicitly documented in `rsx.c`.

### 2. Identical Communication Patterns Across Protocols
- In `benchmark.c`, each `RUN_ALGO` call uses `seed + (unsigned long)rep * size` for `rep = 0..reps-1`.
- Because `compute_degree_vector()` and `gen_neighbours()` use the deterministic SplitMix64 PRNG seeded solely by `(seed, me, P, k, d)`, all four protocols (`PEX`, `PCX`, `RSX`, `NBX`) execute on the **exact same** directed communication graph for every repetition `rep`.
- Warm-up rounds (`-w 1` default) use `(seed - 1 - w)` prior to timed repetitions so lazy MPI connection/collective setup does not bias `PEX` `rep = 0`.

### 3. Irregularity Generator (`d`) Verification
- `d = 0.0` produces uniform out-degree $k_i = k$ for all ranks ($\text{CV} = 0$).
- `d > 0.0` assigns shuffled Zipf weights $w_i = (\text{pos}(i) + 1)^{-d}$, rounds to $[1, P-1]$, and adjusts deficits/surpluses in rank-weight order so $\sum_{i=0}^{P-1} k_i = P \cdot k$ exactly.
- Verified via local Python simulation of the exact algorithm across `(P=16, k=4)`, `(P=32, k=4)`, and `(P=8, k=2)`:
  - `P=16, k=4`: $\sum k_i = 64$ ($\bar{k} = 4.00$) for all $d$; $\text{CV}(k_{\text{out}})$ increases monotonically: `0.0000` ($d=0$), `0.5229` ($d=0.5$), `1.0533` ($d=1.0$), `1.2990` ($d=1.5$), `1.3550` ($d=2.0$), `1.3693` ($d=3.0$).
  - `P=32, k=4`: $\sum k_i = 128$ ($\bar{k} = 4.00$) for all $d$; $\text{CV}(k_{\text{out}})$ increases monotonically: `0.0000` ($d=0$), `0.5962` ($d=0.5$), `1.4537` ($d=1.0$), `1.8957` ($d=1.5$), `2.1278` ($d=2.0$), `2.1866` ($d=3.0$).

### 4. Memory Allocation & Cleanup Check
- All `malloc`/`calloc`/`realloc` calls in `common.h`, `pex.c`, `pcx.c`, `rsx.c`, and `nbx.c` are checked for `NULL` (aborting via `MPI_Abort` on failure).
- Zero-element allocations (`n_send == 0`, `n_recv == 0`, `count == 0`) are guarded with `(n > 0 ? n : 1)`.
- Receive buffer ownership is cleanly transferred to `RecvList` and freed by `recvlist_free(&out)` in `benchmark.c`.
- Dead variable `recvcnt_per_rank` in `pcx.c` removed.

### 5. MPI Synchronization & Message-Matching Check
- **PEX**: `MPI_Alltoall` exchanges byte counts; `MPI_Irecv` posted for `recvcounts[r] > 0` with `r` and `PEX_TAG`; `MPI_Isend` posted for each unique `nl->dests[i]`; `MPI_Waitall` completes both. Deadlock-free.
- **PCX**: `MPI_Reduce_scatter` computes exact `my_incoming_count`; `MPI_Isend` posted before `my_incoming_count` iterations of `MPI_Probe(MPI_ANY_SOURCE, PCX_TAG)` + `MPI_Recv`; `MPI_Waitall` completes sends. Deadlock-free.
- **RSX**: `MPI_Win_fence(MPI_MODE_NOPRECEDE)` → `MPI_Accumulate(..., MPI_SUM)` → `MPI_Win_fence(MPI_MODE_NOSUCCEED)` computes `my_count`; `MPI_Isend` posted before `my_count` iterations of `MPI_Probe(MPI_ANY_SOURCE, RSX_TAG)` + `MPI_Recv`; `MPI_Waitall` completes sends. Deadlock-free assuming functional MPI RMA.
- **NBX**: `MPI_Issend` (synchronous mode) + event loop polling `MPI_Iprobe(MPI_ANY_SOURCE, NBX_TAG)`/`MPI_Recv` + `MPI_Testall(n_send, send_reqs, ...)` → `MPI_Ibarrier` → `MPI_Test(&barrier_req, ...)`. Matches Algorithm 2 and Theorem 5 (Consistency Option 4); deadlock-free.
- **Validation**: `validate()` now checks per-rank exact incoming count via `MPI_Allreduce`, `msg.size == expected_msg_size`, `msg.src` validity and uniqueness, every payload byte, and global `sent == recv`.

### 6. Local Compilation & Remaining Limitations
- **Local MPI compilation**: `mpicc` is **not installed** on this Windows machine (only `gcc.exe` and `python.exe` are present), so the C/MPI code has **not** yet been compiled or executed with an MPI compiler.
- **Python scripts**: `parse_results.py` and `plot_results.py` passed `python -m py_compile` syntax checks; `plot_scaling()` reference-line bug and hardcoded `P=16` are fixed.
- **Cluster PBS / Intel MPI prerequisites (still unverified)**:
  - `scripts/run_sweep.pbs` and `scripts/run_all.sh` use valid PBS syntax and `>` overwrite, and group runs per `P`, but `nodes`, `ppn`, queue name, `mpivars.sh` path, `mpirun` bootstrap/machinefile flags, and the previously reported PBS account/environment discrepancy remain **unverified** until inspected on the cluster with user approval.

### Updated Readiness Status

| Component | Status |
|-----------|--------|
| `src/common.h`, `src/pex.c`, `src/pcx.c`, `src/rsx.c`, `src/nbx.c`, `src/benchmark.c`, `src/Makefile` | **Ready for transfer & cluster compilation/validation** (subject to `mpicc` build and `-v` validation test on cluster) |
| `scripts/parse_results.py`, `scripts/plot_results.py` | **Ready** (syntax verified) |
| `scripts/run_sweep.pbs`, `scripts/run_all.sh` | **Syntax fixed; parameters pending cluster inspection** (do not submit until cluster nodes/queues/account are verified) |

