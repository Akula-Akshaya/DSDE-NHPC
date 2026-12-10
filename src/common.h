/* common.h -- Shared utilities for DSDE benchmark
 * PPoPP 2010: Hoefler, Siebert, Lumsdaine
 * Reproduction & extension project -- IIITB BT2024215
 */
#ifndef COMMON_H
#define COMMON_H

#include <mpi.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>

/* ------------------------------------------------------------------ */
/* Timing helper                                                      */
/* ------------------------------------------------------------------ */
static inline double wtime(void) { return MPI_Wtime(); }

/* ------------------------------------------------------------------ */
/* Portable deterministic 64-bit PRNG (SplitMix64)                    */
/* ------------------------------------------------------------------ */
static inline uint64_t splitmix64_next(uint64_t *state) {
    uint64_t z = (*state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline double rng_u01(uint64_t *state) {
    /* 53-bit uniform double in [0.0, 1.0) */
    return (double)(splitmix64_next(state) >> 11) * (1.0 / 9007199254740992.0);
}

/* ------------------------------------------------------------------ */
/* Neighbour-list generation                                          */
/*   d == 0.0 : uniform out-degree k_i = k for all ranks              */
/*   d  > 0.0 : Zipf-like power-law weights w_i = (perm[i] + 1)^(-d)  */
/*              normalized and adjusted so:                           */
/*                1) 1 <= k_i <= P - 1 for all i                      */
/*                2) sum_i k_i == P * k  (exact mean = k)             */
/*              Higher d => monotonically higher skew / CV(k_out).    */
/* ------------------------------------------------------------------ */
typedef struct {
    int *dests;   /* array of unique destination ranks != me */
    int  ndests;  /* actual out-degree of this rank          */
} NeighbourList;

/*
 * Compute per-rank out-degree array `deg[0..P-1]` identically on all ranks
 * from `seed`, preserving sum(deg) == P * k with 1 <= deg[i] <= P - 1.
 */
static inline void compute_degree_vector(int P, int k, double d,
                                         uint64_t seed, int *deg)
{
    if (d <= 0.0) {
        for (int i = 0; i < P; i++) deg[i] = k;
        return;
    }

    int *order = (int *)malloc((size_t)P * sizeof(int));
    double *w  = (double *)malloc((size_t)P * sizeof(double));
    if (!order || !w) {
        fprintf(stderr, "compute_degree_vector: malloc failed\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    for (int i = 0; i < P; i++) order[i] = i;

    /* Deterministic Fisher-Yates shuffle of rank order using global seed */
    uint64_t gstate = seed ^ 0xA5A5A5A5A5A5A5A5ULL;
    for (int i = P - 1; i > 0; i--) {
        int j = (int)(rng_u01(&gstate) * (double)(i + 1));
        if (j > i) j = i;
        int tmp = order[i]; order[i] = order[j]; order[j] = tmp;
    }

    /* order[0] gets highest weight, order[P-1] gets lowest weight */
    double sum_w = 0.0;
    for (int pos = 0; pos < P; pos++) {
        int r = order[pos];
        w[r] = pow((double)(pos + 1), -d);
        sum_w += w[r];
    }

    long target_total = (long)P * (long)k;
    long total = 0;
    for (int i = 0; i < P; i++) {
        long val = (long)llround(((double)target_total * w[i]) / sum_w);
        if (val < 1)     val = 1;
        if (val > P - 1) val = P - 1;
        deg[i] = (int)val;
        total += val;
    }

    /* Adjust integer rounding difference while keeping 1 <= deg[i] <= P - 1
     * and preserving monotonic concentration on high-weight ranks. */
    for (int pos = 0; pos < P && total < target_total; pos++) {
        int r = order[pos];
        while (total < target_total && deg[r] < P - 1) {
            deg[r]++;
            total++;
        }
    }
    for (int pos = P - 1; pos >= 0 && total > target_total; pos--) {
        int r = order[pos];
        while (total > target_total && deg[r] > 1) {
            deg[r]--;
            total--;
        }
    }

    free(order);
    free(w);
}

static inline NeighbourList gen_neighbours(int me, int P, int k, double d,
                                           unsigned long seed)
{
    NeighbourList nl;
    if (P < 2) {
        nl.ndests = 0;
        nl.dests  = NULL;
        return nl;
    }

    int *deg = (int *)malloc((size_t)P * sizeof(int));
    if (!deg) {
        fprintf(stderr, "gen_neighbours: malloc failed\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    compute_degree_vector(P, k, d, (uint64_t)seed, deg);
    int actual_k = deg[me];
    free(deg);

    nl.ndests = actual_k;
    nl.dests  = (int *)malloc((size_t)(actual_k > 0 ? actual_k : 1) * sizeof(int));
    if (!nl.dests) {
        fprintf(stderr, "gen_neighbours: malloc failed\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    /* Fisher-Yates over ranks != me using per-rank deterministic state */
    int *pool = (int *)malloc((size_t)(P - 1) * sizeof(int));
    if (!pool) {
        fprintf(stderr, "gen_neighbours: malloc failed\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    int idx = 0;
    for (int r = 0; r < P; r++) {
        if (r != me) pool[idx++] = r;
    }

    uint64_t rstate = (uint64_t)seed + (uint64_t)(me + 1) * 1000003ULL;
    for (int i = 0; i < actual_k; i++) {
        int j = i + (int)(rng_u01(&rstate) * (double)(P - 1 - i));
        if (j >= P - 1) j = P - 2;
        int tmp = pool[i]; pool[i] = pool[j]; pool[j] = tmp;
    }
    if (actual_k > 0) {
        memcpy(nl.dests, pool, (size_t)actual_k * sizeof(int));
    }
    free(pool);
    return nl;
}

/* ------------------------------------------------------------------ */
/* Result buffer (list of received messages)                          */
/* ------------------------------------------------------------------ */
typedef struct { char *buf; int size; int src; } RecvMsg;

/* Receive storage is preallocated by recvlist_init, outside the timed region.
 * slots holds cap buffers of msg_bytes each; message i lives in slot i.
 * The maximum in-degree is P-1 (unique sources), so cap = P-1 always suffices. */
typedef struct {
    RecvMsg *msgs;
    char    *slots;
    int      count;
    int      cap;
    int      msg_bytes;
} RecvList;

/* Call before the timed region. Allocates all receive storage. */
static inline void recvlist_init(RecvList *rl, int cap, int msg_bytes) {
    rl->cap       = cap > 0 ? cap : 1;
    rl->msg_bytes = msg_bytes > 0 ? msg_bytes : 1;
    rl->count     = 0;
    rl->msgs  = (RecvMsg *)malloc((size_t)rl->cap * sizeof(RecvMsg));
    rl->slots = (char *)malloc((size_t)rl->cap * (size_t)rl->msg_bytes);
    if (!rl->msgs || !rl->slots) {
        fprintf(stderr, "recvlist_init: malloc failed\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

/* Receive buffer for message index i (no allocation). */
static inline char *recvlist_at(RecvList *rl, int i) {
    return rl->slots + (size_t)i * (size_t)rl->msg_bytes;
}

static inline void recvlist_push(RecvList *rl, char *buf, int size, int src) {
    if (rl->count >= rl->cap) {
        fprintf(stderr, "recvlist_push: capacity exceeded\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    rl->msgs[rl->count].buf  = buf;
    rl->msgs[rl->count].size = size;
    rl->msgs[rl->count].src  = src;
    rl->count++;
}

static inline void recvlist_free(RecvList *rl) {
    free(rl->msgs);
    free(rl->slots);
    rl->msgs = NULL; rl->slots = NULL; rl->count = 0; rl->cap = 0;
}

/* ------------------------------------------------------------------ */
/* Message payload generation & byte-level verification               */
/* ------------------------------------------------------------------ */
static inline char *make_payload(int src, int dst, int msg_size) {
    char *buf = (char *)malloc((size_t)(msg_size > 0 ? msg_size : 1));
    if (!buf) {
        fprintf(stderr, "make_payload: malloc failed\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    for (int i = 0; i < msg_size; i++) {
        buf[i] = (char)((src + dst + i) & 0xFF);
    }
    return buf;
}

/* ------------------------------------------------------------------ */
/* Full validation:                                                   */
/*   1) Every received message has size == expected_msg_size          */
/*   2) Valid, unique sender rank != me                               */
/*   3) Every byte of payload matches make_payload(src, me, msg_size) */
/*   4) Per-rank received count matches exact expected in-degree      */
/*   5) Global sent count == global received count                    */
/* ------------------------------------------------------------------ */
static inline void validate(const char *algo_name, const NeighbourList *nl,
                            const RecvList *out, int expected_msg_size,
                            MPI_Comm comm)
{
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    int local_err = 0;

    /* Compute exact expected incoming count at each rank */
    int *send_ind = (int *)calloc((size_t)size, sizeof(int));
    int *recv_ind = (int *)calloc((size_t)size, sizeof(int));
    int *seen_src = (int *)calloc((size_t)size, sizeof(int));
    if (!send_ind || !recv_ind || !seen_src) {
        fprintf(stderr, "validate: calloc failed\n");
        MPI_Abort(comm, 1);
    }

    for (int i = 0; i < nl->ndests; i++) {
        send_ind[nl->dests[i]]++;
    }
    MPI_Allreduce(send_ind, recv_ind, size, MPI_INT, MPI_SUM, comm);
    int expected_in = recv_ind[rank];

    if (out->count != expected_in) {
        fprintf(stderr, "[%s rank %d] VALIDATION ERROR: recv count %d != expected %d\n",
                algo_name, rank, out->count, expected_in);
        local_err = 1;
    }

    for (int i = 0; i < out->count; i++) {
        const RecvMsg *m = &out->msgs[i];
        if (m->size != expected_msg_size) {
            fprintf(stderr, "[%s rank %d] VALIDATION ERROR: msg %d size %d != %d\n",
                    algo_name, rank, i, m->size, expected_msg_size);
            local_err = 1;
            continue;
        }
        if (m->src < 0 || m->src >= size || m->src == rank) {
            fprintf(stderr, "[%s rank %d] VALIDATION ERROR: invalid src %d\n",
                    algo_name, rank, m->src);
            local_err = 1;
            continue;
        }
        seen_src[m->src]++;
        if (seen_src[m->src] > 1) {
            fprintf(stderr, "[%s rank %d] VALIDATION ERROR: duplicate msg from src %d\n",
                    algo_name, rank, m->src);
            local_err = 1;
        }
        for (int b = 0; b < expected_msg_size; b++) {
            char exp_b = (char)((m->src + rank + b) & 0xFF);
            if (m->buf[b] != exp_b) {
                fprintf(stderr, "[%s rank %d] VALIDATION ERROR: payload mismatch from src %d at byte %d\n",
                        algo_name, rank, m->src, b);
                local_err = 1;
                break;
            }
        }
    }

    long gs = nl->ndests, gr = out->count;
    long total_sent = 0, total_recv = 0;
    MPI_Reduce(&gs, &total_sent, 1, MPI_LONG, MPI_SUM, 0, comm);
    MPI_Reduce(&gr, &total_recv, 1, MPI_LONG, MPI_SUM, 0, comm);

    int global_err = 0;
    MPI_Reduce(&local_err, &global_err, 1, MPI_INT, MPI_MAX, 0, comm);

    if (rank == 0) {
        if (global_err || total_sent != total_recv) {
            fprintf(stderr, "[%s] VALIDATION FAILED (sent=%ld recv=%ld)\n",
                    algo_name, total_sent, total_recv);
        } else {
            fprintf(stderr, "[%s] Validation OK: msgs=%ld, size=%d B, payloads verified\n",
                    algo_name, total_sent, expected_msg_size);
        }
    }

    free(send_ind);
    free(recv_ind);
    free(seen_src);
}

/* ------------------------------------------------------------------ */
/* Persistent RMA state for RSX                                       */
/* ------------------------------------------------------------------ */
typedef struct {
    int     *count_buf;
    MPI_Win  win;
} RsxState;

#endif /* COMMON_H */
