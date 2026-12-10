# DSDE Research Progress (living state file)

Project: reproduction and extension of Hoefler, Siebert, Lumsdaine, PPoPP 2010 (PEX, PCX, RSX, NBX).
Research question: how do out-degree skew and message size affect the relative performance of NBX, PCX and RSX?
Cluster work is limited to `/home/student4/BT2024215/DSDE_Project`.

## Stage 1 — Discovery and technical audit (done)

**Local project** (`C:\college\sem5\nhpc\nhpc_project`):
- `src/`: current implementation (PEX, PCX, RSX, NBX, `common.h` with generator and validator, `benchmark.c`, `Makefile`).
- `backup_orig/`: pre-audit versions, preserved.
- `backup_2026-12-10/src/`: copies of `benchmark.c` and `rsx.c` from before today's edits, preserved.
- `scripts/`: parse/plot scripts, `run_all.sh`, `run_sweep.pbs` (from the earlier plan, not validated).
- `docs/implementation_audit.md`: earlier audit. Some items are outdated (its "ready" claims predate the RSX wiring fix).
- `docs/research/mapping_and_cost_model.md`: paper-to-code mapping and cost model (analytical, no measurements).
- `paper/`: two-page draft; results pending.

**Cluster project** (`/home/student4/BT2024215/DSDE_Project`):
- `src/`, `scripts/`: uploaded current code, compiled with `make` (Intel MPI 2018 `mpicc`).
- `code/bench.c`, `code/bench`: older single-file benchmark (fixed 16-int messages, PEX vs NBX only). Not the audited code; kept, not used.
- `experiments/`: `run1.pbs` and `test_mpi.pbs` (older scripts, PBS Pro `select` syntax, not submitted by us today), `validate_dsde.pbs` (correctness, prepared), `diag_hostname.pbs` (diagnostic).
- `results/` and `logs/`: **empty**. No measurements exist on the cluster.
- PBS history filtered to DSDE: none found. No completed DSDE jobs.

**Scheduler status (cluster)**:
- Jobs 35572 (validation) and 35578 (hostname diagnostic) are held with `Hold_Types = s`, `too many failed attempts to run`, `run_count = 21`, `Exit_status = -10`. They never started. This is a scheduler/execution-side problem for this account, not a DSDE code problem.
- `qrls` does not clear a system hold.
- `qsub` on `PATH` resolves to `~/bin/qsub` first. Jobs were submitted with `/opt/pbs/bin/qsub` (verified owner `student4`).
- Other held jobs under this shared account (35318, 35382, 35384) belong to other students' directories. Not touched.
- Jobs owned by `student3` (named `student4_2`) appear in the queue. Not inspected.

**Blocked by permission**: reading `~/bin/qsub` and `~/bin/qstat` on the cluster was denied by the auto-mode classifier. Not retried.

## Stage 1b — Generator claim verification (done, WSL, not cluster)

Audit harness: `scripts/`-external scratch file `gen_audit.c`, compiled against the project's own `src/common.h` with `mpicc -std=gnu99 -Wall -Wextra`. Run output: `/tmp/dsde_local/gen_audit.csv` (WSL).
- 186 configurations: P in {2,3,4,8,16,32,64}, k in {1,2,4,P/2,P-1} (valid only), d in {0,0.5,1,1.5,2,3}, seed 12345.
- Checks per configuration: sum(out-degree) == P*k; 1 <= deg <= P-1 for d>0; no self-messages; no duplicate destinations; per-rank determinism; sum(in-degree) == sum(out-degree).
- **Result: 0 errors in 186 configurations.** Generator behaves as the code comments claim.
- P=32, k=4 statistics match the earlier audit doc (CV 0.5962, 1.4537, 1.8957, 2.1278, 2.1866 at d=0.5,1,1.5,2,3).

Findings that change the project plan:
1. **Saturation:** at P=32, k=4, d>=1 gives kmax_out = P-1 = 31 (the top rank sends to every other rank). For d=1.5 and d=3.0 the max out-degree is identical, so these are not two distinct skew levels in the maximum. Use fewer, better-separated d values, and report kmax explicitly.
2. **In-degree is not skewed:** max in-degree falls as out-degree skew grows (P=32, k=4: kmax_in = 9, 11, 8, 8, 7, 7 for d = 0, 0.5, 1, 1.5, 2, 3). Destinations are drawn uniformly per sender, so receive-side load stays near binomial. The earlier model (mapping_and_cost_model.md, H2) assumed receivers pay for skew through s_max; **this assumption is not supported by the generator and must be corrected or removed.**
3. Skew here is sender-side only. Any claim about receiver-side imbalance requires a different generator (for example, skewed destination popularity).

## Stage 2 — Implementation correctness (done locally, partly)

Changes made today:
- `src/benchmark.c`: RSX now uses a persistent `MPI_Win` (`rsx_init` before the runs, `rsx_fini` after). Previously it called an undefined function and never created the window (link failure). Backup: `backup_2026-12-10/src/benchmark.c`.
- `src/Makefile`: added `-std=gnu99` (default C89 rejected `for (int i ...)`).
- `src/rsx.c`: unchanged content today, backup at `backup_2026-12-10/src/rsx.c`.

Static audit (source reading, not execution):
- Timing: payload fill and allocation are before the barrier and `t0` in all four protocols. Timed region contains only protocol work.
- Matching: PEX posts Irecv for nonzero counts from `MPI_Alltoall`; PCX probes exactly `s_i` messages from `MPI_Reduce_scatter`; RSX reads its counter after the closing fence; NBX ends only after `MPI_Ibarrier` completes, which requires all synchronous sends to be matched. No deadlock found by reading.
- RSX counter reset happens before the barrier, so a fast rank cannot increment a counter that has not been reset.
- Memory: `validate()` frees its own buffers; benchmark frees receive lists.

**Local correctness run** (WSL Ubuntu 22.04, Open MPI 4.1.2, 8 cores, oversubscribed; a local harness, not the cluster and not timing):
- Matrix: P in {2,3,4,5,8}; k in {1, 2, P-1}; d in {0, 1.5, 3.0}; m in {1, 64, 4096} bytes; `-r 2 -w 1 -v`.
- Result: **135/135 configurations pass**, 1080 `Validation OK` lines, 0 validation errors.
- Mutation test: deliberately off-by-one payload generator in a scratch copy yields `VALIDATION FAILED` for PEX, so the payload check is active.
- Script: `scripts/correctness.sh`. Logs: `/tmp/dsde_local/correctness.log` in WSL (not in the project).

**Zero-message path** (done, scratch copy only): the project generator always gives `deg >= 1` for k >= 1, so zero-destination paths are not reached by normal runs. A scratch copy with the `k >= 1` clamp removed ran `-k 0 -d 0` at P = 2, 4, 8 with `-v`: every protocol validated with 0 messages in every repetition (8 `Validation OK` lines, 0 errors per run). The project source is unchanged; the clamp stays because `k=0` is not an experimental setting.
- Note: a first attempt printed `k=1`, because `make` reused a stale binary after `cp` reset timestamps. Fixed with `make clean`. Its results were discarded.

**Not covered by the correctness runs** (unresolved):
- Only Open MPI was tested locally. The cluster uses Intel MPI 2018. Cross-implementation behaviour is unknown.
- Cluster validation has not run.

## Stage 3 — Experimental investigation (blocked)

- No valid cluster measurements exist.
- Cluster execution is blocked by the scheduler hold described above. It needs an administrator.
- Local MPI timings on this machine (oversubscribed, shared memory) are not valid for the paper's claims about networked clusters. They will not be reported as results.
- Next action when unblocked: submit `validate_dsde.pbs` (approved earlier), then the baseline scaling sweep (needs separate approval).

## Stage 4 — Mathematical analysis (in progress)

- Cost equations, hypotheses H1–H3 and the experiment matrix are in `docs/research/mapping_and_cost_model.md`.
- Still to do: verify the paper's theorem assumptions (`Theorem 1–5`, `Corollary 1`) against our implementation's assumptions, e.g., the NBX consistency option we use (synchronous sends).

## Stage 5 — Evidence and figures (not started)

- Blocked for measurements. Analytical figures possible (cost curves for given L, G, o) but must be labelled analytical.

## Stage 6 — Paper (pending evidence)

- Draft exists at `paper/dsde_two_page.pdf`, with results still pending.

## Unresolved issues

1. Scheduler hold on account `student4` (admin action needed).
2. Zero-message code paths untested.
3. Intel MPI 2018 correctness on the cluster untested.
4. Identity of jobs submitted through `~/bin/qsub`: the wrapper has not been inspected (classifier block).
5. Shared-account contamination: other students' jobs visible under `student4`.

## Stage 2 — Original paper reconstruction (done)

- Full text read: `docs/research/original_paper_analysis.md`. The fetch subagent could not read the PDF; the text layer was intact in the saved copy and was extracted with `pdftotext`.
- Corrected earlier claims: the paper's 28.9× BFS speedup is not attributed to PCX in the text we read (the 15.8×/14.1× PCX comparison is at 2,048 processes). The 5.6× and 3.8× baselines are unnamed.
- Thm 5 option 4 (synchronous send) is what our NBX relies on; argument written out.

## Stage 3 — Source audit (done)

- Full audit with per-item status tags: `docs/research/implementation_audit.md`.
- Cluster `src/` is byte-identical to local (checked).
- No protocol bug found by reading. Deviations recorded: RSX has two fences per round; NBX space is Θ(k); message size fixed, not random.
- Open: Intel MPI behaviour of RMA and `MPI_Issend` untested.

## Stage 4 — Correctness (done locally, not cluster)

- 135/135 validation configurations (re-verified this session against the log `/tmp/dsde_local/correctness.log`: 1080 OK lines, 0 errors).
- Fault injection detects payload corruption.
- Zero-message path passes for all four protocols (scratch copy).

## Stage 5 — Workload and extension audit (done)

- Generator verified (186 configurations, 0 errors), with measured CV, kmax_out and kmax_in (`docs/research/implementation_audit.md` §1; paper Table II).
- **Model correction:** the earlier H2 (receiver-side skew for PCX/RSX) is withdrawn. The generator skews senders only. New prediction: NBX and RSX rise with d through k_max; PCX is flat in d.

## Stage 6 — Paper draft v2 (done, results pending)

- `paper/dsde_two_page.pdf`: two pages. Contains validation evidence, workload statistics (measured, not runtimes), the derived skew prediction, the experiment plan, and the comparison with the original paper's unreproduced numbers.
- No cluster or performance numbers appear in the paper.

## Files changed in this session (for the record)

- `docs/research/original_paper_analysis.md` (new), `docs/research/implementation_audit.md` (new), `docs/research/mapping_and_cost_model.md` (H2 and s_max corrected), `docs/research_progress.md` (this file), `paper/dsde_two_page.html` and `.pdf` (v2), `scripts/correctness.sh` (new).
- Scratch-only (not in project): `gen_audit.c`, `zeromsg.sh`, `mutation.sh`, `zerocheck.sh`, `correctness.sh` copy in WSL `/tmp/dsde_local`.

## Session status — cluster-only execution rule (new)

**Rule:** all compilation and execution of project code happens on the cluster via PBS. Local runs (WSL, Open MPI) are no longer evidence.

**Consequences for existing work:**
- Local correctness matrix (135 configs), zero-message runs, mutation test and generator audit (186 configs) were executed locally. They are **historical development checks only** and must be re-run on the cluster before any claim. Their numbers must not go into a paper as cluster evidence.
- **Paper v2 (`paper/dsde_two_page.pdf`) contains local-execution evidence** (Table I: correctness; Table II: workload statistics computed by running `common.h` locally). Keep v2 unchanged as a checkpoint. The next paper must use only cluster output, or the local-derived tables must be removed.

**Cluster status (checked this session, read-only):**
- Job 35572 (validation, `validate_dsde.pbs`): `H`, `Hold_Types=s`, `run_count=21`, `Exit_status=-10`, comment "too many failed attempts to run". Unchanged.
- Job 35578 (diagnostic `hostname`): same state. Unchanged.
- No new job was submitted: resubmitting identical held jobs is not allowed, and a new job would hit the same account-level hold.
- Shared account lists five `H` jobs in total; three belong to other students' directories and were not touched.

**Prepared this session (on cluster, NOT submitted):**
- `experiments/validate_matrix.pbs`: one PBS job, 8 cores, 30 min. Builds on the compute node, runs the workload audit (`tests/gen_audit.c`), then the 135-configuration correctness matrix with `mpirun -f $PBS_NODEFILE`, writing per-run stdout (CSV), stderr (validation) and `summary.txt` to `results/validation/<jobid>/`. Uses no `--oversubscribe` (Open MPI only).
- `tests/gen_audit.c`: the generator audit, now in the project so it runs on the cluster.
- `scripts/parse_results.py`: malformed rows are now reported with file and line, not silently dropped. Untested.
- `scripts/plot_results.py`: rewritten to draw medians with interquartile error bars and mark points with n < 2. Untested. The `P=16` mentions were removed from titles; the default target P is the largest P in the data.

**Remaining blocker:** scheduler hold on the account. Nothing can run until it clears. Cluster correctness validation (Stage 2) is therefore not done, and no baseline or extension measurements exist.

## Phase 0 — cluster execution blocker (investigated, NOT resolved)

Read-only PBS evidence (our jobs only):
- 35572 (validation) and 35578 (diagnostic) were both placed on `compute00` (`exec_vnode compute00:ncpus=…`). `pbsnodes` showed compute00 with only 2 GB of 126 GB memory free; compute03/04/05/07 were idle.
- `tracejob` for each job: start on the node, then 21 `Obit received … substate:41` messages within about 4 s, then hold `too many failed attempts`. The job never produced an output file, so the failure is before the script runs. The MOM's own error text is not visible to our account.
- New diagnostic 35590 (`experiments/diag_mem.pbs`, `mem=4gb`) was placed on `compute03` (free, 126 GB) and failed the same way (21 obits, held). **Node memory is therefore not the cause.**
- `/home` is a shared filesystem at 99% used (`df`). Disk quota for our account was not checked. Queries that scan `/home` were blocked by the auto-mode classifier and not retried.
- Other users' jobs run on the same nodes, so the scheduler works in general. The failure is specific to our account or to our jobs' execution environment.

### Phase 0 — verified root cause (session 2026-12-10, read-only)

**Storage ruled out (verified):**
- `quota -s`: `Disk quotas for user student4 (uid 1008): none`. No disk quota applies to our account.
- `df -h` on our project path: `/home` 14T used, 129G free (the 99% figure is whole-filesystem, not our account).
- `df -i`: 4% of inodes used.
- Our project: 232 KB, 23 files. Our own writes succeed.
- A quota error about another student's mount path (`/home/malapaka/qnaptrial`) appeared; it is not ours and was not touched.

**Permissions ruled out:** our project directory is `drwxrwxr-x student4`, writable, and PBS output paths are inside it.

**Hooks:** `qmgr -c "list hook"` returns `unauthorized to access hooks data`. Not inspected further.

**Root cause (from the server log, filtered to our three job IDs only):** for every start of 35572, 35578 and 35590 the server logs `Job Run … on exec_vnode (compute00 or compute03)`, then immediately `unable to update attribute resources_used_update.cpupercent in job_obit`. The MOM's job-exit (obituary) report carries a resource attribute that the PBS server does not accept, so the server records each start as a failed attempt. After 21 attempts it holds the job with `Exit_status = -10`. This happens on the first attempt and on every node tested, so it is a server/MOM-side attribute mismatch (pbs_server 14.0.1 reported by `qstat --version`), not a fault in our scripts or storage.

**Can we fix it?** No. The attribute is set by the MOM on the execution node and accepted or rejected by the server, and the relevant configuration (resource definitions, server and MOM versions, hooks) is not accessible to our account. Our job requests cannot change what the MOM reports. We made **no changes** on the cluster during this investigation.

Held jobs of ours: 35572, 35578, 35590. Not deleted (requires authorization).

Earlier hypotheses (superseded): disk quota or 99%-full `/home`, and a site prologue. Both were tested and are not the cause.

Nothing was deleted. Held jobs of ours now: 35572, 35578, 35590 (not removed; deletion needs authorization). The shared account also has held jobs belonging to other students (not touched).

## Experiment preparation (2026-12-10, latest) — no cluster execution, no sweeps submitted

**Read-only cluster check (SSH, `pbsnodes -a`):** compute00, 05, 07 have 40 cores; compute01–04 and 06 have 20 cores. At the query, compute04 and compute05 were `job-exclusive`, the rest `free`. Our design uses 16 ranks per node, exclusive placement (`place=scatter:excl`), so P = 32 spans two nodes.

**Protocol re-audit (source reading):** `docs/research/implementation_audit.md` §6. Round-to-round message separation holds for all four protocols (R). New items: O10 (RSX counter reset as a local store outside an epoch; memory-model question), O11 (silent k clamp to P−1), O12 (placement confound at P=16/32), D5 (per-round metric), D6 (receive allocation inside the timed region), D7 (sender-only skew).

**Design written:** `docs/research/reproduction_and_extension_design.md`.
- Part 1 reproduction: P ∈ {8, 16, 32, 64}, k = 6 at every P (P = 4 removed; no silent clamp, the benchmark now errors on k outside 1…P−1), uniform, m = 512 B fixed (D1), 1000 rounds (paper), 5 warm-ups, validation gate before timing.
- Part 2 extension: P = 32, k = 2, skew uniform/moderate/high = d 0.0 / 0.5 / 1.0, message size small/medium/large = 64 B / 4 KiB / 256 KiB, full 3 × 3 grid, 200 rounds, paired protocol comparison.
- Why k = 2 for the extension: at P = 32, k = 6 saturates the top rank once d reaches 1.0 (analytic estimate, §4.2 of the design), leaving one usable skewed level. k = 2 gives levels ~0 / ~6 / ~16. Estimates only; the cluster `design_check` confirms them.

**Prepared on the cluster (uploaded, checksums verified, NOT compiled, NOT submitted):**
- `tests/design_check.c`: design guard (exit 2 if a skewed level saturates or sums are wrong). Not compiled yet: compilation happens inside the job.
- `experiments/sweep_reproduction.pbs`: `select=4:ncpus=16:mpiprocs=16`, `place=scatter:excl`, 1.5 h. Builds in the job, freezes the binary (MD5 in manifest), gates each P, then 4 × 1000-round timing runs. Expected 4000 rows per P.
- `experiments/sweep_extension.pbs`: `select=2:ncpus=16:mpiprocs=16`, `place=scatter:excl`, 1.5 h. First checks that a reproduction manifest shows all four P points complete; otherwise it stops (writes `results/extension_blocked_<jobid>.txt`). Then runs `design_check` (aborts before MPI if it fails), then gates and times each of the 9 configurations, 800 rows each.
- `experiments/validate_matrix.pbs`: now `place=excl`.
- `src/benchmark.c`: k outside 1…P−1 is now an error, not a silent clamp (audit O11). Uploaded; the cluster copy's MD5 matches local. Not compiled yet.

**Known limitations to state in the paper:** the P ≤ 16 points run on one node; P ≤ 64 in total (paper goes to 16,384); Intel MPI 2018 instead of the paper's systems; sender-only skew; single seed (12345); the timed region includes receive buffer allocation.

**Before either sweep is submitted, the user must approve it.** The scheduler hold (Phase 0) still blocks every job. Order recommended: `validate_matrix.pbs` (once it can run), then `sweep_reproduction.pbs`, then `sweep_extension.pbs`.

## Final read-only review (2026-12-10) — no compile, no run, no submission, no source changes

**Ready (checked by reading):**
- Reproduction configuration is consistent: P ∈ {8, 16, 32, 64}, k = 6 at every P, d = 0, m = 512 B, 1000 rounds, 5 warm-ups, one `-v` gate per P, 4000 rows per P. The benchmark errors on k outside 1…P−1.
- Extension configuration: P = 32, k = 2, d ∈ {0, 0.5, 1.0}, m ∈ {64, 4096, 262144}, 200 rounds, 5 warm-ups, one gate per configuration, 800 rows each.
- All four protocols share the same neighbour lists within each rep: `RUN_ALGO` calls `gen_neighbours` with the same seed for every protocol.
- Validation counts are consistent: a gate run (1 rep) yields 4 "Validation OK" lines; `validate_matrix.pbs` (2 reps) yields 8.
- Output layout matches the loaders: one CSV per `mpirun`, one header each, `.err` and gate files kept out of the raw folder.

**Genuine issues (none fixed; each needs your decision):**
1. **Major, comparison validity: protocols run in blocks, not interleaved.** `RUN_ALGO` runs all reps of PEX, then all of PCX, then RSX, then NBX. Machine drift over the run is therefore confounded with protocol. The "paired" comparison is paired by rep index but the reps sit in different time blocks. Proposed fix: loop over reps on the outside and run the four protocols inside each rep, with the protocol order rotated per rep. This changes timing structure in `src/benchmark.c` and needs re-validation. Not applied.
2. **Major, analysis gap: the design's statistics are not implemented.** No script computes bootstrap CIs of the median or paired protocol differences. `plot_results.py` only draws medians and IQRs. The design document promises both, so either implement them or remove the claim.
3. **Major, figures: filters hardcoded, so plots come out empty.** `plot_results.py` filters for k = 4, m = 64, d = 0. The reproduction uses k = 6 and m = 512, so the scaling figure would be empty. The extension uses k = 2 and m ∈ {4096, 262144}, so the size and skew figures would also be empty. Empty figures are still saved without an error. Fix: pass the filters as arguments per sweep.
4. **Medium, dependency guard is weak.** The extension job checks that *some* reproduction manifest shows success. That manifest could come from an earlier binary with different code. The job can also be submitted before the reproduction finishes; it then exits at once with code 5 and uses a queue slot. Robust fix: submit the extension with `qsub -W depend=afterok:<reproduction_jobid>` (PBS enforces the order), and also compare the benchmark MD5 with the reproduction manifest.
5. **Medium, placement confound (O12).** P ≤ 16 runs on one node; P = 32 on two; P = 64 on four. Transport changes inside the scaling curve, so a scaling slope cannot be attributed to P alone. Comparisons between protocols at the same P are unaffected, since all four share one placement. Control to propose later: P = 16 and P = 32 spread over more nodes (8 ranks per node), after the main results.
6. **Low to medium, RSX memory model (O10), reassessed.** The counter reset is a local store that precedes the next round's opening fence, and no RMA is concurrent with it. Under the MPI-3 rules this looks conforming under both memory models. My earlier concern overstated the risk. It is not resolved: it depends on Intel MPI 2018's behaviour, and the validation gate would catch a wrong count (receive count checked against the in-degree). Keep open until the validation run.
7. **Methodological, D6.** Receive buffers are allocated inside the timed region in all four protocols. Costs are roughly equal across protocols but inflate large-message times. Fix would move the allocation outside timing; this needs your decision because it changes the timed code.
8. **Scope: extension at one scale only.** The skew × size interaction is tested at P = 32 only, so we cannot say whether it holds at other P. k = 2 (extension) and k = 6 (reproduction) are different workloads and must not be pooled in one figure.
9. **Scope: skew is on senders only.** The earlier local generator audit found in-degree barely changes with d (to be re-confirmed by `design_check` on the cluster). So the extension mainly tests the k_max term used by NBX and RSX; PCX's s_max term stays nearly flat. The paper's text has to say this.
10. **Scope: per-round time is the max over ranks.** One slow rank sets the value for the whole round.
11. **Minor.** `validate_matrix.pbs` covers P ≤ 8 only; P = 16–64 and the extension's P = 32 depend on their in-sweep gates. For P = 2 its k list repeats 1 (`1 2 1`). Its `gen_audit` exit code is not checked. The extension creates its result folders even when it is blocked.

**Ready to run once PBS starts jobs (in order):** `validate_matrix.pbs`, then `sweep_reproduction.pbs`, then `sweep_extension.pbs` (after reproduction succeeds). Each still needs your explicit approval.

**Blocked:** the PBS server hold (Phase 0). Nothing can run until it clears. Items 1–4 above need your decision before submission, since 1 and 3 change results or figures.

## Review fixes applied (2026-12-10, NOT compiled, NOT run on the cluster)

Changes (details: `docs/research/reproduction_and_extension_design.md` §8):
1. **Protocol order.** `src/benchmark.c` now generates one neighbour list per repetition and runs the four protocols interleaved, starting from protocol `rep mod 4`. Same workload for all four; row format unchanged.
2. **Receive allocation outside timing.** `src/common.h` (`RecvList` now preallocates P−1 slots via `recvlist_init(rl, cap, msg_bytes)`); `src/pex.c`, `pcx.c`, `rsx.c`, `nbx.c` receive into slots. PEX's request and pointer arrays are allocated before timing too. Closes D6.
3. **Statistics.** `scripts/plot_results.py` rewritten: `--sweep reproduction|extension`, strict design check (missing, duplicate or out-of-design rows are errors), median, quartiles, bootstrap 95% CI of the median (B = 2000, fixed seed), paired differences (protocol − NBX) with CI. Writes `stats.csv`, `paired.csv` and the figures. Hardcoded k = 4 / m = 64 / d = 0 filters removed.
4. **Extension dependency.** `experiments/sweep_reproduction.pbs` writes `binary_md5` and `reproduction_complete 1`. `experiments/sweep_extension.pbs` requires `REPRO_JOBID`, checks both lines, verifies the binary MD5 and runs that frozen binary (no rebuild). Submit with `-W depend=afterok:<id>`.
5. **k check in validation.** `experiments/validate_matrix.pbs` drops k > P−1 (P = 2 had k = 2 after the clamp was removed).

Still required before any data is used:
- Compile and pass the `-v` gate and `validate_matrix.pbs` on the new code (the gates run the interleaved path).
- Run `plot_results.py` on cluster output once (O9 remains open until then).

Limitations kept as documented (not claimed resolved):
- **O10** RSX counter reset: no claim about Intel MPI 2018's memory-model behaviour is made. The validation gate is the test.
- **O12** placement confound: scaling across P mixes process count with node count; within-P comparisons are unaffected.

Scope: reproduction (k = 6) and extension (k = 2) are separate sweeps and are never pooled.

## Status (2026-12-10, latest): local WSL2 experiments complete; paper v3 written

**Environment used (authorised alternative; NOT the cluster):** Windows laptop, WSL2 Ubuntu 22.04, Intel Core i5-1135G7 (4 cores / 8 threads), 15 GB RAM, gcc 11.4.0, Open MPI 4.1.2, shared-memory transport. Every run with P > 4 is oversubscribed (P=8 2×, P=16 4×, P=32 8×, P=64 16× the physical cores). Cluster PBS jobs remain held; no cluster measurement exists.

**Runs (driver `scripts/run_wsl_local.sh`; results in `results/wsl_openmpi/`):**
- Build: 0 compiler warnings. Binary MD5 recorded in `build_manifest.txt`.
- Validation: 108/108 configurations pass (`validation/summary.txt`); generator audit 186 configs, 0 errors.
- Reproduction (k=6, m=512 B, d=0, 1000 reps): P ∈ {8,16,32,64}; all gates pass; 4000 rows per P; `reproduction_complete 1`.
- Extension (P=32, k=2, d ∈ {0,0.5,1.0}, m ∈ {64,4096,262144} B, 200 reps): design check rc=0; 9 gates pass; 800 rows per configuration.
- An earlier validation attempt failed for 54 configurations because Open MPI counts 4 slots; that was a driver issue (oversubscription flag), fixed, and the matrix was rerun in full. The rerun overwrote that attempt's output files, so the failed attempt is documented here only, and it is not counted in any result.

**Analysis (scripts/plot_results.py, run separately per sweep):**
- `results/wsl_openmpi/analysis/reproduction/` and `.../extension/`: stats.csv (median, IQR, bootstrap 95% CI of the median), paired.csv (protocol − NBX with CI), figures (PDF and PNG).
- `results/wsl_openmpi/analysis/outlier_report.csv`: per-protocol min, median, max, max/median, count > 5× median. Nothing removed.

**Paper:** `paper/dsde_final_v3.html` and `paper/dsde_final_v3.pdf` (9 pages, 3 figures embedded). Paper v2 (`paper/dsde_two_page.pdf`) is unchanged.

**Corrections recorded:** `docs/research/cost_models.md` now states that PCX's send side pays k_max·o (the earlier "depends on in-degree only" was wrong), and gives verdicts for predictions P1–P4 after measurement.

**Not done / limitations:** no multi-node or non-oversubscribed measurement; PDF pages were not visually inspected (no poppler in WSL; the PDF's structure was checked, 9 pages and 3 images); the bootstrap CI is on the median, no CI on the bandwidth fit.

## Next concrete actions

1. Re-check jobs 35572 and 35578 (read-only). If the hold is gone, submit `validate_matrix.pbs` (correctness + generator audit) once; it covers the validation job's purpose. Otherwise record the blocker and stop submitting.
2. On the first real output: run `parse_results.py` and `plot_results.py` on the cluster (not locally), inspect the warning counts, and confirm the plots.
3. Resolve Intel MPI behaviour of `MPI_Issend` and RMA fences from the validation output (O3, O5).
4. Baseline and extension sweeps need separate approval before submission.
5. Paper: keep v2 as is. The next PDF comes only after measured data exists.
