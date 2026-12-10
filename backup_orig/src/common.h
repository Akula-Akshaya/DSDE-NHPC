/* common.h – shared utilities for DSDE benchmark
 * PPoPP 2010: Hoefler, Siebert, Lumsdaine
 * Reproduction & extension project — IIITB BT2024215
 */
#ifndef COMMON_H
#define COMMON_H

#include <mpi.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* ------------------------------------------------------------------ */
/* Timing helpers                                                        */
/* ------------------------------------------------------------------ */
static inline double wtime(void) { return MPI_Wtime(); }

/* ------------------------------------------------------------------ */
/* Neighbour-list generation                                            */
/* d == 0.0  : uniform random k neighbours                             */
/* d  > 0.0  : power-law: each process's degree ~ Pareto(d)           */
/* ------------------------------------------------------------------ */
typedef struct {
    int *dests;   /* array of destination ranks     */
    int  ndests;  /* actual out-degree of this rank */
} NeighbourList;

/*
 * Generate neighbour list for rank `me` out of `P` processes.
 *   k    = target out-degree (mean for d>0, exact for d==0)
 *   d    = irregularity (0 = uniform, >0 = power-law shape param)
 *   seed = per-rank RNG seed
 */
static NeighbourList gen_neighbours(int me, int P, int k, double d,
                                    unsigned long seed)
{
    NeighbourList nl;
    srand48(seed + (long)me * 1000003L);

    int actual_k = k;
    if (d > 0.0) {
        /* Pareto-distributed degree; floor so min=1 */
        double u = drand48();
        if (u < 1e-9) u = 1e-9;
        double pareto = (double)k / pow(u, 1.0 / d);
        actual_k = (int)pareto;
        if (actual_k < 1)   actual_k = 1;
        if (actual_k > P-1) actual_k = P-1;
    }

    nl.ndests = actual_k;
    nl.dests  = (int *)malloc(actual_k * sizeof(int));
    if (!nl.dests) { fprintf(stderr, "malloc fail\n"); MPI_Abort(MPI_COMM_WORLD,1); }

    /* Fisher-Yates over ranks ≠ me */
    int *pool = (int *)malloc((P-1) * sizeof(int));
    int  idx  = 0;
    for (int r = 0; r < P; r++) if (r != me) pool[idx++] = r;
    for (int i = 0; i < actual_k; i++) {
        int j = i + (int)(drand48() * (P - 1 - i));
        int tmp = pool[i]; pool[i] = pool[j]; pool[j] = tmp;
    }
    memcpy(nl.dests, pool, actual_k * sizeof(int));
    free(pool);
    return nl;
}

/* ------------------------------------------------------------------ */
/* Result buffer (list of received messages)                           */
/* ------------------------------------------------------------------ */
typedef struct { char *buf; int size; int src; } RecvMsg;

typedef struct {
    RecvMsg *msgs;
    int      count;
    int      cap;
} RecvList;

static inline void recvlist_init(RecvList *rl) {
    rl->cap  = 16;
    rl->count = 0;
    rl->msgs  = (RecvMsg *)malloc(rl->cap * sizeof(RecvMsg));
}

static inline void recvlist_push(RecvList *rl, char *buf, int size, int src) {
    if (rl->count == rl->cap) {
        rl->cap *= 2;
        rl->msgs = (RecvMsg *)realloc(rl->msgs, rl->cap * sizeof(RecvMsg));
    }
    rl->msgs[rl->count].buf  = buf;
    rl->msgs[rl->count].size = size;
    rl->msgs[rl->count].src  = src;
    rl->count++;
}

static inline void recvlist_free(RecvList *rl) {
    for (int i = 0; i < rl->count; i++) free(rl->msgs[i].buf);
    free(rl->msgs);
    rl->msgs = NULL; rl->count = 0; rl->cap = 0;
}

/* ------------------------------------------------------------------ */
/* Validation: verify total messages received == total sent globally   */
/* ------------------------------------------------------------------ */
static void validate(int local_sent, int local_recv, MPI_Comm comm) {
    long gs = local_sent, gr = local_recv;
    long total_sent, total_recv;
    MPI_Reduce(&gs, &total_sent, 1, MPI_LONG, MPI_SUM, 0, comm);
    MPI_Reduce(&gr, &total_recv, 1, MPI_LONG, MPI_SUM, 0, comm);
    int rank; MPI_Comm_rank(comm, &rank);
    if (rank == 0) {
        if (total_sent != total_recv)
            fprintf(stderr, "VALIDATION FAILED: sent=%ld recv=%ld\n",
                    total_sent, total_recv);
        else
            fprintf(stderr, "Validation OK: total msgs=%ld\n", total_sent);
    }
}

/* ------------------------------------------------------------------ */
/* Message payload generation (simple pattern fill)                    */
/* ------------------------------------------------------------------ */
static char *make_payload(int src, int dst, int msg_size) {
    char *buf = (char *)malloc(msg_size);
    if (!buf) { fprintf(stderr, "malloc\n"); MPI_Abort(MPI_COMM_WORLD,1); }
    for (int i = 0; i < msg_size; i++)
        buf[i] = (char)((src + dst + i) & 0xFF);
    return buf;
}

#endif /* COMMON_H */
