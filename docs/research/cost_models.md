# Communication Cost Models for PEX, PCX, RSX and NBX

Scope: analytic derivation of the per-round cost of each protocol as implemented in `src/`, under a LogGP-style model. Symbols:

| Symbol | Meaning |
|---|---|
| P | number of processes |
| k_i | out-degree of rank i (number of messages it sends) |
| s_i | in-degree of rank i (number of messages it receives) |
| k_max, s_max | max over i of k_i, s_i |
| M = Σ k_i | total messages per round (= P·k with mean k) |
| m | message size in bytes (fixed per run) |
| L | network/transport latency per message |
| o | CPU overhead per send or receive |
| o_p | CPU cost of one MPI_Probe/Iprobe |
| G | per-byte gap (inverse bandwidth) |
| T_coll(P) | cost of one small collective over P ranks |

**Model assumptions** (LogGP, small-message regime, per round, reported quantity = max over ranks):
- A point-to-point message of m bytes costs about L + o + mG on the critical path. Senders and receivers each serialise their own messages, so a rank that sends k_i messages pays k_i·o plus its bytes times G.
- A collective over P ranks with ⌈log₂P⌉ rounds costs ⌈log₂P⌉·(L + o) plus its data volume times G.
- These are first-order estimates. They are not fitted to the measurements here, and they do not model MPI's internal algorithm switches (eager/rendezvous, Alltoall algorithm choice).

## 1. Per-protocol cost

**PEX** (`src/pex.c`): `MPI_Alltoall` of P ints, then `Irecv`/`Isend` for the nonzero pairs, then `Waitall`.

T_PEX ≈ T_A2A(P) + L + k_max·o + s_max·o + max(k_max, s_max)·m·G

- T_A2A(P): ≥ ⌈log₂P⌉(L+o) for a Bruck-style algorithm, ≈ (P−1)(L+o) for a pairwise algorithm. The actual choice is made by the MPI library and depends on size. We do not know which one Intel MPI 2018 or Open MPI 4.1.2 uses in each case.
- Metadata: each rank sends and receives P ints (4P bytes) in the Alltoall. Total metadata P²·4 bytes per round.
- Space: Θ(P) per rank (count vectors).

**PCX** (`src/pcx.c`): `MPI_Reduce_scatter` with recv counts 1, then `Isend` for k_i messages, then s_i × (`Probe`+`Recv`).

T_PCX ≈ T_RS(P) + L + k_max·o + s_max·(o + o_p) + max(k_max, s_max)·m·G

- T_RS(P): recursive halving costs ⌈log₂P⌉(L+o) plus (P−1)/P·4P·G ≈ 4P·G bytes on the wire per rank.
- Metadata per rank: 4P bytes (the reduce-scatter buffer). Space Θ(P).
- The probe loop runs s_i times, so the receiver-side term is s_max·(o + o_p).

**RSX** (`src/rsx.c`): fence, `k_i` × `MPI_Accumulate` (one int each), fence, read counter, then the same data phase as PCX.

T_RSX ≈ 2·T_fence(P) + k_max·o_acc + L + k_max·o + s_max·(o + o_p) + max(k_max, s_max)·m·G

- T_fence(P): a fence is a synchronisation collective, ≈ ⌈log₂P⌉(L+o). Our round uses **two** fences; the paper's formula counts one global synchronisation. This is deviation D3 and makes our RSX slower than the paper's formula by one collective.
- o_acc: CPU cost of one accumulate. It depends on whether the MPI library handles it in software or hardware. Not measured here.
- Metadata: k_i ints (4 k_i bytes) of accumulate payload. Space Θ(1) (one counter).

**NBX** (`src/nbx.c`): `Issend` per destination, loop of `Iprobe`+`Recv`, `Testall` on sends, `Ibarrier` when sends complete.

T_NBX ≈ k_max·o + L + [handshake] + s_max·(o + o_p) + ⌈log₂P⌉(L + o) + max(k_max, s_max)·m·G

- The handshake term, L, is the extra round trip that a synchronous send needs before it completes. It is what makes option 4 of the paper's Theorem 5 hold: a send completes only after the receive has started.
- T_IB(P) = ⌈log₂P⌉(L+o): the dissemination-based nonblocking barrier, one byte per round.
- Metadata: none. Barrier traffic is one byte per round. Space: k_i send requests and buffers, Θ(k) in our implementation (deviation D4); the paper's Θ(1) counts only the protocol state.
- The paper's worst case, Eq. 2, adds L + k_max·o on top of T_NBX.

## 2. Comparison

| | Communication rounds (critical path) | Synchronisation | Metadata volume per rank | Out-degree term | In-degree term |
|---|---|---|---|---|---|
| PEX | ⌈log₂P⌉ or P−1 (Alltoall) + 1 | Alltoall (dense) | 4P bytes | k_max·o | s_max·o |
| PCX | ⌈log₂P⌉ (reduce-scatter) + 1 | reduce-scatter (dense) | 4P bytes | k_max·o | s_max·(o+o_p) |
| RSX | 2·⌈log₂P⌉ (fences) + 1 | two fences | 4k_i bytes | k_max·(o+o_acc) | s_max·(o+o_p) |
| NBX | ⌈log₂P⌉ (barrier) + 1 | nonblocking barrier + per-message handshake | 0 | k_max·o (+ L) | s_max·(o+o_p) |

Points that follow from the table:

1. **Scaling in P.** PEX and PCX contain a term that grows with P: the Alltoall or reduce-scatter (P−1 rounds in the worst case, or P·4·G bytes of metadata). RSX and NBX contain only log P barrier-type terms. This is the paper's Θ(P) versus Θ(log P) split.
2. **Latency versus bandwidth.** The metadata bytes 4P·G are negligible for small P. For P ≤ 64 on a shared-memory node, the dense term is dominated by per-round software latency, not bandwidth. For the message data, all four protocols send the same bytes on the critical path, max(k_max, s_max)·m·G. So bandwidth does not separate them. The difference comes from per-message overhead and synchronisation.
3. **Skew.** Under our generator, k_max rises with d (raised senders) and s_max does not (Table II in the v2 draft). Therefore:
   - NBX and RSX have a skew term k_max·o (plus o_acc for RSX). Their time should increase with d.
   - PCX's receive-side terms depend only on s_max, which is flat in d. **Correction (2026-12-10, after measurement):** PCX's send side also pays k_max·o, as the equation in §1 shows, so its time is not flat in d. The original statement was wrong.
   - PEX's terms also depend on k_max (through the send side), so it should rise with d, but its dense Alltoall term dominates at larger P.
4. **Message size.** Let c_p be the message-size-independent part of protocol p, so T_p ≈ c_p + b·m with b = max(k_max, s_max)·G, which is common to all four. As m grows, the spread of T_p across protocols should shrink in relative terms, since the shared term dominates. The absolute gap c_p − c_q stays roughly constant. The size at which this happens depends on G and on the eager/rendezvous switch point of the MPI library, which we do not know.

## 3. Predicted orderings (falsifiable)

- **P1.** At fixed d = 0 and k, time increases with P for PEX and PCX faster than for RSX and NBX, once the dense term dominates. *Refuted if* RSX or NBX grows faster than PEX/PCX over the measured range.
- **P2.** RSX is slower than NBX at every point, because of the second fence and the accumulate overhead. *Refuted if* RSX is faster at any configuration with a non-overlapping CI.
- **P3.** PCX's slope in d is not different from zero (CI includes zero). NBX's and RSX's slope in d is positive (CI excludes zero). *Refuted if* PCX shows a positive slope excluding zero, or NBX/RSX show none.
- **P4.** For the extension (P = 32, k = 2), the spread of protocol times relative to their median shrinks as m increases from 64 B to 256 KiB. *Refuted if* the relative spread does not shrink.

## 3a. Verdicts after measurement (WSL2, Open MPI 4.1.2, oversubscribed; see paper v3)

- **P1 not supported.** Growth from P=8 to P=64: PEX ×26.1, PCX ×23.1, NBX ×21.4, RSX ×21.9. The growth is common to all protocols under oversubscription.
- **P2 supported** (8 of 9 extension configurations and all four reproduction points have paired intervals excluding zero). The exception is 256 KiB at d = 0.
- **P3 contradicted for PCX** (the send-side k_max term; see correction in §2). In-degree is flat (s_max = 6, 5, 5). Partly supported for RSX and for NBX at 64 B; NBX is flat at 4 KiB.
- **P4 not supported as a monotone trend.** Max/min protocol medians at d = 0: 1.40 (64 B), 1.42 (4 KiB), 1.20 (256 KiB).
- **Bandwidth term:** the direction holds (256 KiB medians rise 3.4–3.8× as k_max goes 2 → 16), but two fits give per-byte costs of about 2.9 and 7 ns/B, so the linear bytes model is only approximate in this environment.
- **Unexplained:** the 4 KiB null in the skew effect; the RSX−NBX gap growing faster than log P (attributed tentatively to oversubscription; not tested).

## 4. What the measurements can and cannot say

- The local environment (WSL2, Open MPI 4.1.2, 4 physical cores with SMT, oversubscribed for every P above 4) has a shared-memory transport. Its L, o and G are not network values, and oversubscription adds scheduling delay that is not in the model. Therefore measured absolute times cannot be used to estimate L, o or G for the paper's systems.
- The predictions above are about **orderings and trends**, which are the quantities the paper's claims rest on. Confirming them under oversubscription is weak evidence and must be labelled that way.
- The cluster (Intel MPI 2018, network, 16 cores per node) would be the better environment, but its PBS jobs are held (job-obit failure). No cluster numbers exist.
