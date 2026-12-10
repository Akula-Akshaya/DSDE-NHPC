# DSDE Project Presentation Script (3–4 minutes)

Before recording: open the project folder and the corrected paper, `paper/dsde_final_v5_2page.pdf`. Use the corrected Table IV in that PDF, not `results/wsl_openmpi_selection_three_blocks/decision_3block.csv`, which still uses the older one-direction rule.

---

## 0:00 – 0:25 Introduction

**Say:**
"Hi, I'm going to present my project on Dynamic Sparse Data Exchange in MPI. Processes send messages to partners they cannot identify in advance. I reimplemented four protocols from Hoefler, Siebert and Lumsdaine's 2010 paper, measured them on one WSL2 laptop, and added a workload-aware extension."

**Show:** `paper/dsde_final_v5_2page.pdf`, title and abstract.

---

## 0:25 – 0:55 The four protocols

**Say:**
"PEX uses MPI_Alltoall to exchange counts. PCX uses MPI_Reduce_scatter to get the in-degree. RSX uses one-sided accumulates between two fences. NBX uses synchronous sends, probing, and a nonblocking barrier for termination."

**Show:** `src/pex.c` line 17 (`pex`), `src/pcx.c` line 16 (`pcx`), `src/rsx.c` line 39 (`rsx_exec`), `src/nbx.c` line 18 (`nbx`). Point to each function header.

---

## 0:55 – 1:25 Implementation and workload

**Say:**
"All four protocols use one shared workload generator. Each process gets a degree, and the skew parameter d weights the senders. Within a round, every protocol gets the same neighbour list. The benchmark rotates the protocol order each round, and reports the maximum time over ranks."

**Show:**
- `src/common.h` line 53, `compute_degree_vector`.
- `src/common.h` line 117, `gen_neighbours`.
- `src/benchmark.c` lines 134–143: the timed round loop, the rotated order on line 138, and the MPI_Reduce with MPI_MAX on line 143.

---

## 1:25 – 1:50 Experimental setup

**Say:**
"The reproduction runs P equals 8, 16, 32 and 64, with k=6 and 512-byte messages. The extension runs P=32, with k of 2, 6 and 12, skew of 0, 0.5 and 1, and message sizes of 64 bytes, 4 KiB and 256 KiB. The laptop has four cores, so every run with P above 4 is oversubscribed."

**Show:** `paper/dsde_final_v5_2page.pdf`, the measurement environment box and section III-a, Setup and statistics.

---

## 1:50 – 2:30 Main results

**Say:**
"In the reproduction, PEX and PCX are the two fastest protocols at every P, and NBX is third. This does not match the original paper, which finds NBX fastest at large scale. One oversubscribed laptop cannot test that claim. In the extension, the table shows time rising with k at every message size."

**Show:** `paper/dsde_final_v5_2page.pdf`, section III-b with Figure 1 and Table I, then section III-c with Table II.

---

## 2:30 – 2:50 Skew and message size

**Say:**
"Skew raises time at k=2 for 64 bytes and for 256 KiB. At 4 KiB, most ratios show no clear effect. For k=6 at 64 bytes, the effect is also small."

**Show:** `paper/dsde_final_v5_2page.pdf`, section III-d and Figure 2(b).

---

## 2:50 – 3:25 Three-block repeatability

**Say:**
"I measured the 18 feasible configurations in three blocks on one session day. Blocks 2 and 3 use the same seed. For the six 64-byte configurations, PCX had the lowest median in all 18 block-configuration cells. But the between-block shifts were larger than the within-block confidence intervals. Under my rule, no configuration qualifies as a reliable protocol-selection rule. Four 64-byte configurations are separated in every block, but they are still classed as session-dependent. The 10% threshold is my analysis choice, not a standard."

**Show:** `paper/dsde_final_v5_2page.pdf`, section III-f with Table III, then Table IV.

---

## 3:25 – 3:45 Challenges

**Say:**
"There are four challenges. First, nine of the 27 configurations are infeasible, because the degree cap saturates. I did not store per-round counts for them, so I report only that they were not measured. Second, correctness: I ran a validation matrix of 108 runs, and all pass. Third, oversubscription makes timings noisy. Fourth, between-block variation limits what the confidence intervals can show, so I report them only within a block."

**Show:**
- `src/common.h` line 53, `compute_degree_vector`, for the degree bounds.
- `src/benchmark.c` line 103, the "no silent clamping" error.
- `results/wsl_openmpi/validation/summary.txt`, the last line showing total=108 pass=108 fail=0.
- `paper/dsde_final_v5_2page.pdf`, section III-a, the extension grid paragraph on infeasible configurations.

---

## 3:45 – 4:00 Conclusion and limitations

**Say:**
"In short, PEX and PCX are fastest in my reproduction. PCX shows a setup-dependent advantage for small messages on this machine. That is not a general selection rule. The limitations are one WSL2 laptop, oversubscription, no multi-node runs, and only three extension blocks. Thank you."

**Show:** `paper/dsde_final_v5_2page.pdf`, section IV, Conclusion and Limitations.
