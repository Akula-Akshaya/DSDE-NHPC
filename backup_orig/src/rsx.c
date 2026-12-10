/* rsx.c — RSX (Remote Summation) for DSDE
 *
 * Phase 1: MPI_Accumulate (MPI_SUM) a counter on each destination rank
 *          then MPI_Win_fence to synchronize
 * Phase 2: probe for exactly that many incoming messages
 *
 * Time:  Θ(log P)   Space: Θ(1) per process
 * Requires MPI-2 RMA (fully available in MPI-3.1 / Intel MPI 2018)
 */

#include "common.h"

#define RSX_TAG 45

double rsx(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate)
{
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    recvlist_init(out);

    /* ---------------------------------------------------------------- */
    /* Create a window of one integer per process                       */
    /* ---------------------------------------------------------------- */
    int my_count = 0;          /* will be atomically accumulated into   */
    MPI_Win win;
    MPI_Win_create(&my_count, sizeof(int), sizeof(int),
                   MPI_INFO_NULL, comm, &win);

    MPI_Barrier(comm);
    double t0 = wtime();

    /* Phase 1a: accumulate +1 into each destination's counter          */
    MPI_Win_fence(MPI_MODE_NOPRECEDE, win);

    int one = 1;
    for (int i = 0; i < nl->ndests; i++) {
        MPI_Accumulate(&one, 1, MPI_INT,
                       nl->dests[i], 0, 1, MPI_INT,
                       MPI_SUM, win);
    }

    /* Phase 1b: fence to complete all accumulations                    */
    MPI_Win_fence(MPI_MODE_NOSUCCEED, win);
    /* After fence, my_count holds the number of incoming messages      */

    /* ---------------------------------------------------------------- */
    /* Phase 2: post sends; probe for my_count messages                 */
    /* ---------------------------------------------------------------- */
    int         n_send    = nl->ndests;
    MPI_Request *send_reqs = (MPI_Request *)malloc((n_send ? n_send : 1) * sizeof(MPI_Request));
    char       **send_bufs = (char **)      malloc((n_send ? n_send : 1) * sizeof(char *));

    for (int i = 0; i < n_send; i++) {
        send_bufs[i] = make_payload(rank, nl->dests[i], msg_size);
        MPI_Isend(send_bufs[i], msg_size, MPI_BYTE,
                  nl->dests[i], RSX_TAG, comm, &send_reqs[i]);
    }

    for (int r = 0; r < my_count; r++) {
        MPI_Status status;
        MPI_Probe(MPI_ANY_SOURCE, RSX_TAG, comm, &status);
        int count;
        MPI_Get_count(&status, MPI_BYTE, &count);
        char *rbuf = (char *)malloc(count > 0 ? count : 1);
        MPI_Recv(rbuf, count, MPI_BYTE,
                 status.MPI_SOURCE, RSX_TAG, comm, MPI_STATUS_IGNORE);
        recvlist_push(out, rbuf, count, status.MPI_SOURCE);
    }

    if (n_send > 0) MPI_Waitall(n_send, send_reqs, MPI_STATUSES_IGNORE);

    double t1 = wtime();

    MPI_Win_free(&win);

    for (int i = 0; i < n_send; i++) free(send_bufs[i]);
    free(send_bufs); free(send_reqs);

    if (do_validate)
        validate(n_send, out->count, comm);

    return t1 - t0;
}
