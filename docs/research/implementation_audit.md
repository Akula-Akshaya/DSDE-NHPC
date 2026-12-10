# Implementation Audit (Stage 3)

Scope: `src/common.h`, `src/pex.c`, `src/pcx.c`, `src/rsx.c`, `src/nbx.c`, `src/benchmark.c`, `src/Makefile` as they exist locally on 2026-12-10, and their upload on the cluster at `/home/student4/BT2024215/DSDE_Project/src`. Method: source reading, comparison with the original paper (`original_paper_analysis.md`), and the local tests named below. No cluster execution has occurred.

Status tags: **V** = verified by a test run in this session (local Open MPI); **R** = verified by reading only; **D** = deviation from the paper; **O** = open issue.

## 1. Workload generator (`common.h`: `compute_degree_vector`, `gen_neighbours`)

| Item | Status | Evidence |
|---|---|---|
| `sum deg = P·k` exactly | **V** | `gen_audit.c`: 186 configurations (P in {2..64}, several k, d in {0..3}), 0 errors |
| `1 ≤ deg ≤ P−1` for d > 0 | **V** | same harness |
| No self-messages, no duplicate destinations | **V** | same harness |
| Deterministic per (seed, P, k, d) and identical on every rank | **V** | harness checks `gen_neighbours` twice per rank; ranks derive the degree vector from the same seed |
| Total in-degree = total out-degree | **V** | harness |
| CV(out-degree) increases monotonically with d (P=32, k=4) | **V** | CV = 0, 0.596, 1.454, 1.896, 2.128, 2.187 for d = 0, 0.5, 1, 1.5, 2, 3 |
| Skew is sender-side only: max in-degree does not grow with d | **V** | P=32, k=4: kmax_in = 9, 11, 8, 8, 7, 7 |
| **O1. Saturation.** At d ≥ 1 with P=32, k=4 the top rank sends to all P−1 others (kmax_out = 31), so d = 1.5 and d = 3.0 give the same maximum out-degree. The clamp `val > P−1` is reached. | **V** (measured) | `gen_audit.csv` |
| **O2. Rounding fix-up** can leave a rank at deg = P−1 with low-weight ranks above 1. Acceptable, but the skew shape at large d is determined by the clamp, not by d. | **R** | `compute_degree_vector` lines 98–111 |
| **D1.** The paper's microbenchmark uses random sizes 1–1024 B and static k; ours uses fixed m and controlled-mean skewed k. | **D** | paper §4.3 |
| Not implemented: destination-popularity (receiver-side) skew. | **D** | source |

Action: report kmax_out for every (P, k, d); use d values that do not saturate for the chosen P (for P=32, choose d ≤ 1).

## 2. Protocols

### PEX (`pex.c`)
- Flow: `MPI_Alltoall` on P ints → `MPI_Irecv` for nonzero counts → `MPI_Isend` for dests → `MPI_Waitall` on recvs, then sends. Timed region matches the others.
- Matching: tag `PEX_TAG=43`; one message per (src, dst) per round; receive size taken from the count vector.
- **R** Deadlock-free: receives are posted before sends are waited on; sends are nonblocking.
- **R** `sendcounts[dests[i]] = msg_size` assumes unique destinations, which the generator guarantees (see §1). Documented in comment; not asserted.
- **D2.** Paper Thm 1 Θ(P) metadata space: matches (`sendcounts` and `recvcounts` are P ints). The dense `MPI_Alltoall` is the paper's `T_PE`.

### PCX (`pcx.c`)
- Flow: `MPI_Reduce_scatter` with recvcounts = 1 gives `my_incoming_count`; `MPI_Isend` for dests; blocking `MPI_Probe(MPI_ANY_SOURCE, PCX_TAG)` + `MPI_Recv` exactly `my_incoming_count` times; `MPI_Waitall` on sends.
- **R** Matches Algorithm 1 (paper §3.2). Probe count equals the census output, so no receive is unmatched.
- **R** Uses blocking `MPI_Probe` inside the timed loop: safe because exactly `my_incoming_count` messages are in flight for this round (proof: every destination's send is matched by one probe at its receiver).
- Minor: `sendvec` and `recvcounts_rs` are allocated inside the untimed region, as intended.

### RSX (`rsx.c`, `rsx_init`, `rsx_exec`, `rsx_fini`)
- Flow: reset local counter → `MPI_Barrier` → `MPI_Win_fence(NOPRECEDE)` → `MPI_Accumulate(+1)` per dest → `MPI_Win_fence(NOSUCCEED)` → read counter → `MPI_Isend` → probe/recv × count → `MPI_Waitall`.
- **R** Counter reset is ordered before the barrier, so no rank can increment a counter that has not been reset for this round.
- **R** The window is created once (`rsx_init`) and freed once (`rsx_fini`), outside timed regions, matching the paper's Thm 3 assumption that the synchronisation structure is amortised.
- **D3.** The paper's Thm 3 `T_RSX = L + k·o + T_BC + T_DT` has one global synchronisation. Our round uses **two** fences (open and close). This adds one collective, so our RSX is expected to be slower than the paper's formula; report it, do not fix it to match the formula.
- **O3.** The paper reports RSX deadlocking with one-sided MPI on BlueGene/P. Our RSX has only been run locally on Open MPI (**V**, 135 configurations), not on Intel MPI 2018 (cluster untested).
- **O4.** `MPI_Accumulate` with `MPI_SUM` into a window with `MPI_Win_create` (not `MPI_Win_allocate`): correct on the local test; Intel MPI behaviour unknown.

### NBX (`nbx.c`)
- Flow: `MPI_Issend` per dest → loop { `MPI_Iprobe(ANY)` + `MPI_Recv` if found; if barrier active `MPI_Test(barrier)`, else `MPI_Testall(sends)` and, when done, `MPI_Ibarrier` } → exit when barrier completes.
- Matches Algorithm 2 (paper §3.4). Structure:
  - Consistency option 4 (paper Thm 5): `MPI_Issend` completes only when the receive has started, so the barrier is entered only after every destination has started receiving every message. Argument written in `original_paper_analysis.md` §4.
  - Deadlock-freedom: receives happen only after a successful probe; the loop never blocks.
- **R** `MPI_Testall(n_send, send_reqs, &sends_done, …)` is re-called every loop iteration until done; once `sends_done` is set the barrier starts and `Testall` is not called again. Correct.
- **D4.** Paper Thm 4 gives Θ(1) space. Our NBX holds `k` send requests and `k` payload buffers, so implementation space is Θ(k) (k = out-degree). Report separately.
- **O5.** NBX relies on Intel MPI 2018 `MPI_Issend` having handshake (rendezvous) semantics. The paper says some MPIs implement Ssend with an extra round-trip for small messages (§3.4); this affects the timing, not correctness. Untested on cluster.
- **O6.** Fixed tag `NBX_TAG=42`. Safe here because each round ends with a completed barrier, so no message of round r can be matched in round r+1. Documented, not asserted.

## 3. Benchmark harness (`benchmark.c`)

| Item | Status | Notes |
|---|---|---|
| Same neighbour lists for all four protocols per (rep, seed) | **R** | `gen_neighbours(rank, size, k, d, seed + rep·size)` is evaluated per protocol call; deterministic |
| Warm-up rounds, untimed | **R** | `-w` default 1; warm-up seeds `seed−1−w` are disjoint from timed seeds `seed + rep·size` for rep ≥ 0 (`seed` = 12345) |
| Reported time = max over ranks | **R** | `MPI_Reduce(MPI_MAX)` per repetition |
| Validation outside timed region | **R** | `validate()` is called after `t1` in each protocol |
| RSX wiring (fixed today) | **V** | Previously called an undefined function; `rsx_init` / `rsx_fini` now bracket the run (backup `backup_2026-12-10/src/benchmark.c`) |
| Zero-message path | **V** (scratch copy only) | k clamp removed in a scratch copy: P = 2, 4, 8, all four protocols validated with 0 messages. Project source keeps `k ≥ 1` |
| **O7.** Repetitions are per-round timings reported individually, not an aggregate with CI; the statistics belong in the analysis scripts (`parse_results.py`), which have not been run on any cluster output | **O** | — |
| **O8.** `-s` seed changes all protocols' patterns together; no per-configuration seed sweep yet | **O** | — |

## 4. Build and environment

| Item | Status | Notes |
|---|---|---|
| Local build (Open MPI 4.1.2, gcc 11.4, `-std=gnu99 -Wall -Wextra`) | **V** | No warnings. Source at `/tmp/dsde_local/src` in WSL (copy, not the project) |
| Cluster build (Intel MPI 2018, `mpicc`) | **V** | `make` in `src/` on the cluster produced `benchmark` with no warnings; `-std=gnu99` needed (default C89 rejects `for (int i …)`). Cluster `src/` files are byte-identical to local (diff check this session) |
| Cluster run of `benchmark` | **not done** | Blocked by scheduler hold (jobs 35572, 35578) |
| `Makefile` | **R** | `CFLAGS` has `-std=gnu99 -O2 -Wall -Wextra -g`; `LDLIBS = -lm` |

## 5. Scripts

| File | Status | Notes |
|---|---|---|
| `scripts/correctness.sh` | **V** | Ran as the 135-configuration matrix (`total=135 pass=135 fail=0`) |
| `scripts/run_sweep.pbs`, `scripts/run_all.sh` | **R, not run** | Written in the earlier plan with PBS-Pro-incompatible `#PBS` variables and `>>` output (earlier audit). Not submitted. Do not use as-is |
| `scripts/parse_results.py`, `scripts/plot_results.py` | **R, not run** | The `plot_scaling` reference-line bug is fixed in the current file (line 92 uses `data["PEX"][1][0]`, checked by grep). Scripts have not been executed on any output. **O9.** Run on real data before use; hardcoded P=16 still appears in comments and must be checked |
| Cluster `experiments/run1.pbs`, `test_mpi.pbs` (older, from before this project state) | **R, not submitted** | Uses `select` (PBS Pro) and runs `./code/bench` (an older, different benchmark: fixed 16-int messages, PEX vs NBX only). Not part of the audited code |

## 6. Re-audit for experiment preparation (source reading, this session)

Question: can back-to-back rounds in the benchmark mix messages from one round into the next? Checked for all four protocols.

| Protocol | Why a round cannot consume the next round's messages | Status |
|---|---|---|
| PEX | `MPI_Alltoall` at the start of every round is a collective; no rank can post round r+1 receives until every rank has entered it, which is after its round-r `Waitall` | **R** |
| PCX | `MPI_Reduce_scatter` at the start of every round is a collective with the same argument; the round-r+1 `Isend`s are issued after it | **R** |
| RSX | Round r's counter is read before a rank enters round r+1's barrier. Round r+1's reset precedes that barrier, and round r+1's accumulates follow it, so no accumulate of round r+1 can land before the read of round r or be lost to the reset | **R** (memory-model caveat, O10) |
| NBX | Each round ends only after the nonblocking barrier completes, which requires every synchronous send of the round to be matched; `MPI_Barrier` also precedes each round's `t0` | **R** |

Other re-audit items:
- **O10 (new).** RSX resets `*st->count_buf` by a local store, outside any access epoch, after the previous round's closing fence. Under the MPI-3 separate memory model this is not guaranteed to be visible to remote accumulates; under the unified model it is. Intel MPI's memory model for `MPI_Win_create` is unknown. Fix candidate, not applied: reset inside a fence epoch, or use `MPI_Win_allocate` and the unified model check. Decide after the cluster validation run.
- **D5 (new).** Reported time is per round (max over ranks), not the paper's accumulated time. Sum over rounds to compare.
- **D6 (new, fixed in code 2026-12-10, not yet compiled).** Receive buffers used to be allocated (`malloc`) inside the timed region in all four protocols. They are now preallocated by `recvlist_init` before timing; the protocols receive into slots. Protocol order is also interleaved per repetition (driver change, same workload).
- **D7 (new).** Workload skew is on the sender side only (out-degree). Receiver-side popularity skew is not generated.
- **O11 (resolved).** `benchmark` used to clamp k to 1…P−1 silently. It now exits with an error if k is outside that range (`src/benchmark.c`). P = 4 was removed from the reproduction, so k = 6 is never clamped. Not yet compiled or run on the cluster: verify in the validation job.
- **O12 (new).** Placement confound in the reproduction design: P ≤ 16 runs on one node, P = 32 on two nodes.

## 7. Summary of open issues

1. O1 generator saturation at d ≥ 1 for P=32 with k=4 → extension uses k=2 (see `reproduction_and_extension_design.md` §4.2) and runs `design_check` as a guard.
2. O3/O5 Intel MPI behaviour of RMA fences and `MPI_Issend` untested.
3. O7 statistics not yet produced from any real output.
4. O9 plotting scripts need re-verification on cluster output.
5. O10 RSX counter-reset memory model (new).
6. O11 silent k clamp (new). O12 placement confound (new).
7. D1–D7 deviations must be stated in the paper (message size, RSX fences, NBX space, workload, per-round metric, receive allocation in the timed region, sender-only skew).
8. Cluster execution blocked by the scheduler hold.
