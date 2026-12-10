
# Paper-to-Code Mapping and Cost Model (DSDE, PPoPP 2010)

Status legend: **[P]** = claim from Hoefler, Siebert, Lumsdaine (PPoPP 2010), not re-measured here.
**[A]** = our analytical model, derived below from the code. **[M]** = measured (none yet; all cluster runs are blocked, see the end).

## 1. Problem and notation

Each of P processes holds k_i destinations. Sparse exchange: process i sends one m-byte message to each destination; receivers know neither their senders nor their count. Parameters: P processes, k average out-degree, m message bytes, L network latency, o per-message CPU overhead, G per-byte gap, B_c collective cost. **[P]** Paper's lower bound: any DSDE protocol needs Ω(log P) time (barrier-type consensus), Corollary 1.

## 2. Algorithm-to-code mapping

| Protocol | Paper algorithm | Code file | Communication calls (verified in source) | Structure |
|---|---|---|---|---|
| PEX | Sec. 3.1, personalized exchange | `src/pex.c` | `MPI_Alltoall` (count vector, 1 int/rank), `MPI_Irecv` per nonzero count, `MPI_Isend` per destination, `MPI_Waitall` | Phase 1 dense metadata, Phase 2 point-to-point |
| PCX | Sec. 3.2, Algorithm 1 | `src/pcx.c` | `MPI_Reduce_scatter` (one 0/1 int per rank), `MPI_Isend` per destination, `s_i` × (`MPI_Probe(ANY_SOURCE)`+`MPI_Recv`) | Phase 1 reduce-scatter gives s_i; Phase 2 receive exactly s_i |
| RSX | Sec. 3.3, remote summation | `src/rsx.c` | `MPI_Win_fence` (open), `MPI_Accumulate(+1)` per destination, `MPI_Win_fence` (close), `MPI_Isend`, s_i × probe+recv | RMA counter increments; window persists across rounds (`rsx_init`/`rsx_fini`) |
| NBX | Sec. 3.4, Algorithm 2 | `src/nbx.c` | `MPI_Issend` per destination, loop of `MPI_Iprobe(ANY)`+`MPI_Recv`, `MPI_Testall` on sends, then `MPI_Ibarrier` + `MPI_Test` | Dynamic termination via synchronous sends + nonblocking barrier |

Correspondence checks (from source, not yet tested):
- Timed region `[t0,t1]` contains only protocol work in all four files. Payload fill and buffer allocation are before `MPI_Barrier`. This matches the stated methodology change.
- All four protocols receive identical neighbour lists for a given (seed, rep): `gen_neighbours` is a pure function of (me, P, k, d, seed).
- `validate()` checks, per rank: in-degree count, message size, unique valid source, and every payload byte.

## 3. Communication flow (per protocol, one round)

```
PEX   : [all] --Alltoall(counts)--> [all]  ;  [i] --Irecv/Isend--> dests  ;  Waitall
PCX   : [all] --Reduce_scatter(0/1)--> s_i ;  [i] --Isend--> dests ; s_i x (Probe, Recv)
RSX   : fence | i --Accumulate(+1)--> dests | fence ; read count=s_i ; Isend ; s_i x (Probe, Recv)
NBX   : i --Issend--> dests ; loop { Iprobe/Recv ; when sends done: Ibarrier ; until barrier done }
```

## 4. Complexity derivation (paper's bounds, re-derived against our code)

Let t_c = cost of one small collective step, t_p = cost of one point-to-point message (latency-dominated for small m).

- **PEX [P]:** Alltoall of P ints is Θ(P) time under the paper's model (linear-step algorithm), Θ(P) space for the count vector. Phase 2 adds k·t_p. Total Θ(P) time, Θ(P) space.
- **PCX [P]:** Reduce_scatter over P ints costs Θ(P) data (recursive halving gives Θ(P) bytes), and each process stores the P-vector. Θ(P) time and space.
- **RSX [P]:** Fence and Accumulate are O(k) local work with one global fence per phase. The fence is a collective, so Θ(log P) with a tree synchronization. Space is one int. Θ(log P) time, Θ(1) space.
- **NBX [P]:** Ibarrier completes in Θ(log P) rounds. Synchronous sends make the send-completion test local. Space Θ(1) beyond the k pending requests. Θ(log P) time, Θ(1) space.

Important caveat: these are asymptotic. At small P the constants (k·o, L) can dominate, which is hypothesis H1 below.

## 5. Our analytical cost model (not in the paper)

We model the per-round time of each protocol as a sum of collective and point-to-point terms, then predict which term dominates as k, m and skew vary.

**[A] Cost equations** (per process, per round; max over ranks is what the benchmark reports):

- T_PEX(P,k,m) = T_A2A(P) + k·(o + L) + max_i(s_i)·m·G + k·o_recv
  - T_A2A(P) ≈ (P−1)·(L + 4·G) for the linear algorithm. The dense term grows with P, independent of k.
- T_PCX(P,k,m) = T_RS(P) + k·(o + L + m·G) + s_max·(o_probe + o_recv)
  - T_RS(P) ≈ log2(P)·L + P·4·G (recursive halving). s_max is the maximum in-degree; under our generator it stays nearly flat in d (Stage 1b).
- T_RSX(P,k,m) = T_fence + k·T_acc + T_fence' + k·(o + L + m·G) + s_max·(o_probe + o_recv)
  - T_fence ≈ log2(P)·L (one fence per epoch, two per round).
  - T_acc is the cost of one remote accumulate. We expect it near o_rma, which is not measured.
- T_NBX(P,k,m) = k·o_issend + max_i(k_i)·(L + m·G) + T_IB(P) + s_max·(o_probe + o_recv)
  - T_IB(P) ≈ ceil(log2 P)·L (dissemination barrier).

**What the model predicts (to be tested, not assumed):**
1. Dense terms (PEX: P; PCX: P via Reduce_scatter) grow with P. Sparse terms (RSX, NBX: log P) grow slowly. Crossover in P depends on L and G.
2. Message size m enters only through m·G on the critical path. For small m the protocols should be indistinguishable apart from the dense/sparse term. For large m the critical path is set by the most loaded link, which is governed by max_i(k_i)·m·G.
3. **Corrected (Stage 1b and original paper §3.4 / Eq. 2):** our generator raises the maximum *out*-degree `k_max` while the maximum *in*-degree `s_max` stays flat (measured: P=32, k=4, kmax_in 9 → 7 as d goes 0 → 3). The paper's own worst-case term for NBX, `L + k·o` with `k` the maximum neighbourhood, and RSX's `k` accumulates per process, therefore grow with `k_max`. PCX's per-round work depends on P and on `s_max`, which the generator does not change. So the skew effect should appear in NBX and RSX, and PCX should be nearly flat in d. The earlier claim that PCX/RSX pay skew at the receiver is withdrawn.

**Our extension question (concrete):** For fixed P and mean k, how does the ordering of NBX, PCX and RSX change as (a) skew d increases and (b) message size m increases? Our cost model predicts the sign of the difference in each regime. The prediction is falsifiable: if the measured ordering does not change with d at small m, the model is wrong.

## 6. Hypotheses (falsifiable)

- **H1 (paper's asymptotics at small P):** at P ≤ 32 the observed ordering is not monotone in P, because constant overheads (k·o, L) dominate. *Falsified if* a monotone trend in P with R² > 0.9 across ≥ 4 process counts holds for all three protocols.
- **H2 (skew sensitivity, corrected):** at fixed P, mean k and m, NBX's and RSX's time increases with d through k_max (paper Eq. 2 term `k·o`), while PCX's time is flat in d because s_max is flat under our generator. *Falsified if* PCX's slope vs. d is not indistinguishable from zero (95% CI includes zero over ≥ 10 repetitions), or if NBX's slope vs. k_max is not positive with a CI excluding zero.
- **H3 (message size):** the message size at which the four protocols' ordering changes is set by the link gap G; below that size the dense/sparse term decides. *Falsified if* the ordering is the same for all m tested.

## 7. Experimental methodology (smallest meaningful set)

Priority order, each run is a PBS job and needs approval before submission:

1. **Correctness (`-v`), must pass before any timing:** P=4, k=2, m=64, d∈{0,1.5}, r=3, w=1. Passing this is the gate.
2. **Baseline reproduction (scaling in P):** d=0, k=4, m=64, P∈{4,8,16,32} (final list set after the node query). Repetitions: r=10 per point, w=1 warm-up. Report median and IQR, with a bootstrap 95% CI of the median over reps.
3. **Extension A (skew):** P and k fixed from step 2, m=64, d∈{0,1.5,3.0}. Report the achieved CV(out-degree) per run to confirm skew was applied.
4. **Extension B (message size):** P and k fixed, d=0 and d=3.0, m∈{1,64,512,4096} bytes. Two skew levels give the interaction.

Statistics: per-point median and 95% CI from repeated runs. Compare protocols with a paired test over the same (rep, seed) since all four share the same neighbour lists. Report variability (CV) for every point. No point is reported without its repetitions.

## 8. Current blocker (scheduler, not code)

- Validation job 35572 and the diagnostic job 35578 are both held by the scheduler with `Hold_Types = s`, `comment = job held, too many failed attempts to run`.
- Diagnostic job 35578 shows `run_count = 21`, `Exit_status = -10`, and `stime` is set. The scheduler tried to start the job 21 times within seconds and the execution side failed each time, before the script ran. The script's first line never executed (no `.o`/`.e` output file was created).
- A one-line script that prints the hostname fails the same way. The failure is therefore in the scheduler or execution side for this account, not in the DSDE code.
- Earlier held jobs under this shared account (35318, 35382, 35384) point to other students' directories. They are not ours and are not touched.

Nothing in the DSDE code can be tested until the hold is cleared. Measurements: none yet.
