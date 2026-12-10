/* rsx.c -- RSX (Remote Summation) for DSDE
 *
 * Phase 1: MPI_Accumulate (MPI_SUM) a counter on each destination rank,
 *          synchronized with MPI_Win_fence
 * Phase 2: Post MPI_Isend for all data, then probe+receive exactly s_i msgs
 *
 * Time:  Theta(log P)   Space: Theta(1) per process
 *
 * Window lifecycle:
 *   rsx_init() creates a persistent MPI_Win once across all benchmark rounds
 *   (matching BSP iterative usage and Theorem 3 of Hoefler et al., PPoPP 2010).
 *   rsx_exec() resets the local counter before MPI_Barrier and times one round.
 *   rsx_fini() frees the MPI_Win after all repetitions complete.
 */

#include "common.h"

#define RSX_TAG 45

void rsx_init(MPI_Comm comm, RsxState *st)
{
    MPI_Alloc_mem((MPI_Aint)sizeof(int), MPI_INFO_NULL, &st->count_buf);
    *st->count_buf = 0;
    MPI_Win_create(st->count_buf, (MPI_Aint)sizeof(int), (int)sizeof(int),
                   MPI_INFO_NULL, comm, &st->win);
}

void rsx_fini(RsxState *st)
{
    MPI_Win_free(&st->win);
    MPI_Free_mem(st->count_buf);
    st->count_buf = NULL;
    st->win = MPI_WIN_NULL;
}

double rsx_exec(RsxState *st, NeighbourList *nl, int msg_size, MPI_Comm comm,
                RecvList *out, int do_validate)
{
    int rank;
    MPI_Comm_rank(comm, &rank);

    recvlist_init(out);

    int n_send = nl->ndests;

    /* Pre-allocate send requests & payloads before timing */
    MPI_Request *send_reqs = (MPI_Request *)malloc(
        (size_t)(n_send > 0 ? n_send : 1) * sizeof(MPI_Request));
    char **send_bufs = (char **)malloc(
        (size_t)(n_send > 0 ? n_send : 1) * sizeof(char *));
    if (!send_reqs || !send_bufs) {
        fprintf(stderr, "rsx_exec: malloc failed\n");
        MPI_Abort(comm, 1);
    }
    for (int i = 0; i < n_send; i++) {
        send_bufs[i] = make_payload(rank, nl->dests[i], msg_size);
    }

    /* Reset local RMA counter outside active epoch, then synchronize */
    *st->count_buf = 0;

    MPI_Barrier(comm);
    double t0 = wtime();

    /* Phase 1: Remote summation via RMA Accumulate + Fence */
    MPI_Win_fence(MPI_MODE_NOPRECEDE, st->win);

    int one = 1;
    for (int i = 0; i < n_send; i++) {
        MPI_Accumulate(&one, 1, MPI_INT,
                       nl->dests[i], 0, 1, MPI_INT,
                       MPI_SUM, st->win);
    }

    MPI_Win_fence(MPI_MODE_NOSUCCEED, st->win);

    int my_count = *st->count_buf;

    /* Phase 2: Post nonblocking sends; wildcard-probe for my_count msgs */
    for (int i = 0; i < n_send; i++) {
        MPI_Isend(send_bufs[i], msg_size, MPI_BYTE,
                  nl->dests[i], RSX_TAG, comm, &send_reqs[i]);
    }

    for (int r = 0; r < my_count; r++) {
        MPI_Status status;
        MPI_Probe(MPI_ANY_SOURCE, RSX_TAG, comm, &status);
        int count = 0;
        MPI_Get_count(&status, MPI_BYTE, &count);
        char *rbuf = (char *)malloc((size_t)(count > 0 ? count : 1));
        if (!rbuf) {
            fprintf(stderr, "rsx_exec: recv malloc failed\n");
            MPI_Abort(comm, 1);
        }
        MPI_Recv(rbuf, count, MPI_BYTE,
                 status.MPI_SOURCE, RSX_TAG, comm, MPI_STATUS_IGNORE);
        recvlist_push(out, rbuf, count, status.MPI_SOURCE);
    }

    if (n_send > 0) MPI_Waitall(n_send, send_reqs, MPI_STATUSES_IGNORE);

    double t1 = wtime();

    for (int i = 0; i < n_send; i++) free(send_bufs[i]);
    free(send_bufs);
    free(send_reqs);

    if (do_validate) {
        validate("RSX", nl, out, msg_size, comm);
    }

    return t1 - t0;
}
