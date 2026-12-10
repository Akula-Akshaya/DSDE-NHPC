# Original Paper Analysis: Hoefler, Siebert, Lumsdaine (PPoPP 2010)

Source: full text read from the PDF at `https://htor.ethz.ch/publications/img/hoefler-dsde-protocols.pdf` (saved locally by the fetch harness; text extracted with `pdftotext`). Paper section numbers are the paper's own. Tags used below:
- **[P]** = paper's claim, with the paper's assumptions.
- **[O]** = our reading or derivation.
- **[M]** = measured by us (none yet).

## 1. Problem

Definition 1 [P]: an SDE is "sparse" when the maximum neighbourhood size `k = max_{p,c} |N_pc| = O(log P)`. Definition 2 [P]: a DSDE is an exchange where receivers do not know their senders in advance. **Our benchmark matches this setting** (each rank knows only its destinations; `gen_neighbours` is the only place sources are implied). Note that the paper's `k` is a *maximum*, not a mean. Our `-k` flag sets a mean (`sum deg = P·k`) and the skew generator then increases `k_max`. That makes our `k_max` the quantity the paper's bounds depend on.

## 2. Model

LogGP [P, §2.2]: `L` latency, `o` per-message CPU overhead, `g` injection gap, `G` per-byte time, `P` processes. A point-to-point message of `s` bytes costs `L + 2o + (s-1)G`. Assumes in-order delivery per channel and one CPU per endpoint.

Note [O]: the paper's `T_BC(P)`, `T_RS(P)` and `T_PE(P)` are **lower bounds** derived with `o ≥ g` and small data. They are not measured costs of MPI library routines. Any claim that "PEX is Θ(P) on our machine" is a statement about the algorithm's communication pattern, not a measured runtime.

## 3. Lemmas and theorems (exact statements)

| Item | Statement [P] | Assumptions relevant to us |
|---|---|---|
| Cor. 1 | `T_BC(P)` (small broadcast/census) satisfies `log2(P)·o ≤ T_BC ≤ log2(P)·(L+2o)`; `T_BC = Θ(log P)` | Postal-model tree, small data, `o ≥ g` |
| Lemma 2 | `T_RS(P) ≥ G(P−1) + (L+2o−G)·log2 P`; `T_RS = Ω(P)` | Iannello's bound; tight for `L ≥ g` |
| Lemma 3 | `T_PE(P) ≥ T_RS(P)`; `T_PE = Ω(P)` | Personalised exchange of small data |
| Lemma 4 | Data phase `T_DT ≤ T_BC(k)`; `T_DT = O(log P)` when `k = O(log P)` | Each process knows all neighbours |
| Thm 1 | PEX: `S = Θ(P)`, `T = T_PE + T_DT = Θ(P)` | Metadata vector of length P |
| Thm 2 | PCX: `S = Θ(P)`, `T = T_RS + T_DT = Θ(P)` | Table of P entries per process |
| Thm 3 | RSX: `S = Θ(1)`, `T = L + k·o + T_BC(P) + T_DT = Θ(log P)` | One atomic counter; global synchronisation costs `T_BC` |
| Thm 4 | NBX: `S = Θ(1)`, `T = T_BC(P) + T_DT = Θ(log P)` | Consistency option satisfied (Thm 5) |
| Eq. (2) | Worst-case NBX with explicit point-to-point synchronisation: `T'_NBX = T_NBX + L + k·o` | Synchronous sends add a handshake per message; **`k` is the max neighbourhood** |
| Thm 5 | NBX is correct if one of four consistency conditions holds | Option 4 (sender can detect reception has started) is what MPI_Ssend provides |

### Notes on the theorems [O]
- Thm 3 contains a single `T_BC` (one global sync). Our RSX calls `MPI_Win_fence` **twice** per round (open and close). The paper's formula therefore underestimates our RSX by one `T_BC` term. This is a deviation to report, not a bug.
- Thm 2 and Thm 1 are stated for the *metadata* space. The paper excludes user payload (§2 "Our analyses of spatial complexity are limited to the necessary storage for the protocol itself"). Our `validate()` and payload buffers are outside the protocol space.
- Thm 4's `Θ(1)` space refers to protocol state. Our NBX holds `k` send requests and `k` payload buffers; `k` is the out-degree, so the **implementation** space is Θ(k), not Θ(1). Report this separately.
- The paper's `T_DT` is an upper bound using `k` (max). Skew changes which rank has the max, so a skew study directly exercises this term.

## 4. Consistency and correctness of NBX (Thm 5, §3.4)

The barrier must complete only after every data message is received. The paper lists four sufficient conditions:
1. Synchronous network, barrier injected after data.
2. Strictly FIFO channels and a barrier using all `P−1` outgoing channels (not `log P`).
3. Network can be drained.
4. **Sender can check that reception has started** (provided by a synchronous-mode send).

Our NBX relies on option 4. Argument [O]:
- `MPI_Issend` completes only when the matching receive has started at the destination (MPI standard, synchronous-mode semantics).
- Each rank calls `MPI_Ibarrier` only after `MPI_Testall` reports all its sends complete, i.e., after every destination has started receiving each of its messages.
- The receive loop (`MPI_Iprobe` + `MPI_Recv`) continues until the barrier completes, so messages that arrive while the barrier is active are still received.
- Termination: the barrier completes only when all ranks have entered it, i.e., all sends from all ranks have been matched. Hence every message has started reception before termination; with a matched `MPI_Recv` for each probed message, every message is received.
- Deadlock-freedom: a rank blocked in `MPI_Recv` only after a successful probe, so its message is present; a rank never blocks waiting for a message that will not come.
- **Limitation:** this argument needs the MPI library to implement `MPI_Issend` with rendezvous/handshake semantics. The paper (§3.4) notes that some MPI implementations implement this trivially, which is still correct but slower. Our Intel MPI 2018 behaviour is **unverified**.

Our implementation vs. Algorithm 2: matches the algorithm's structure (lines 1–15). Minor difference: we use `MPI_Testall` over the k send requests instead of a single "all sends finished" flag; this is an equivalent check.

## 5. Experimental setup (paper) [P]

- Systems: Jaguar (Cray XT-4, SeaStar 2 torus, 2.3 GHz Opteron), Intrepid (BlueGene/P, 850 MHz PPC450, hardware barrier network), Big Red (IU, Myrinet 2000 fat tree, Open MPI 1.3.2). Four cores per node; four MPI processes per node.
- LogGP parameters measured per system (Table 1): e.g., Intrepid `L = 4.29 µs, o = 2.87 µs, G = 0.00267 µs/B`; Jaguar `L = 9.90, o = 1.75, G = 0.00058`; Big Red `L = 7.08, o = 11.78, G = 0.00414`.
- Synchronous-send overhead (Table 2): `L_s/L` = 1.17 (Intrepid), 2.57 (Jaguar), 1.13 (Big Red); crossover size `s_s` = 12 KiB, 132 KiB, 1.5 KiB.
- Microbenchmark (§4.3): random out-neighbours, `k = 6` on all systems, message sizes random **1–1024 bytes**, **1000 rounds**, accumulated time. Mersenne Twister RNG. No warm-up described for the microbenchmark (BFS had one warm-up round).
- Application: BFS on balanced Erdős–Rényi graphs with `k ∈ {6, 26, 79}` remote edges per process (Big Red: 15,000 vertices/process; Intrepid: 10,000).

## 6. Reported results (paper) [P], with baselines as stated

| Claim | Value | Stated comparison | Notes |
|---|---|---|---|
| Abstract, Conclusion | NBX 5.6× faster on 8,192 BG/P processes | "best known algorithm" (Conclusion); the baseline is not named in the abstract | The baseline is not named in the text we read; do not assume it is PCX or PEX |
| Conclusion | 3.8× faster on 16,384 Jaguar CPUs | "best known algorithm" | same |
| Abstract, §5.1 | BFS up to 28.9× on 8,192 BG/P | Conclusion says "speedup of a parallel BFS of up to 28.9 times"; the specific baseline is not stated in the text | Uses BG/P hardware barrier (§4), which our cluster lacks |
| §5.1 | BFS on 2,048 processes: 15.8× and 14.1× faster than PCX | the text says "respectively" for k=26 and k=79, which is ambiguous | Do not attribute 28.9× to PCX |
| §5.1 | PEX did not run above 2,048 processes on Intrepid (memory) | — | Confirms PEX cannot be measured at very large P on memory-limited systems |
| §4.3 | RSX deadlocked on Intrepid (one-sided implementation) | — | Our RSX has not been tested on Intel MPI 2018 |
| §4.3 | Jaguar: PEX/PCX faster below 2,048 processes; NBX faster from 2,048 | — | Crossover is system-dependent |
| §4.3 | Big Red: PEX/PCX faster; NBX overtakes at about P = 400 | — | |

**Correction to our earlier documents:** `docs/implementation_audit.md` and the draft paper state that the 28.9× result was "vs PCX" at 8,192 processes. The paper does not state the baseline for 28.9× in the text we read. The 15.8×/14.1× PCX comparison is at 2,048 processes. Our documents must not repeat the earlier attribution.

## 7. Limitations the paper states

- Synchronous-send overhead is modelled as worst case (Eq. 2); real MPI may embed the handshake in the reliability protocol.
- LibNBC's barrier (dissemination) is not optimised for the torus; Intrepid used a hardware barrier. NBX's advantage at scale depends on barrier quality.
- Benchmarks use balanced graphs; the paper says unequal neighbourhoods favour NBX more, but the microbenchmark uses static sizes.
- Algorithm choice is system-dependent; the paper proposes an adaptive library but does not implement one.

## 8. What this means for our project

1. **Reproducible claims (if measured on our cluster):** the ordering of protocols vs. P (paper Figures 2–3) and whether NBX overtakes PEX/PCX at some P. Our machine differs (Intel MPI, 20 cores/node, different network) so crossovers are not expected to match.
2. **Not reproducible here:** the 5.6×, 3.8×, 28.9× speedups (BG/P, Cray, 8,192–16,384 processes) and the BG/P hardware barrier. We will not claim them.
3. **Our extension is not in the paper:** the paper uses random `k`-neighbourhoods and random sizes 1–1024 B. It does not vary out-degree skew (`k_max` vs. `k_mean`) or fix `m`. The paper's worst-case term `L + k·o` uses `k = k_max`. Our skew generator changes exactly this quantity, so the extension is a direct test of the paper's own `k_max` dependence [O]. This is the defensible contribution.
4. **Deviations from the paper to report:** fixed vs. random message size; mean `k` controlled with skew (paper uses static `k`); RSX has two fences per round; NBX's Θ(1) space is Θ(k) in implementation; Intel MPI instead of the paper's systems.

## 9. Open questions

- Which baseline gives the paper's 5.6× and 3.8×? Not stated in the text we read; resolve from the slides or the authors if needed, or report them as unnamed.
- Whether MPI_Issend on Intel MPI 2018 uses handshake semantics (needed for Thm 5 option 4).
- Whether our RSX fence pair changes the `T_BC` count enough to alter the RSX prediction.
