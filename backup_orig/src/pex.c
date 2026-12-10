/* pex.c — PEX (Personalized Exchange) for DSDE
 *
 * Phase 1: MPI_Alltoall to broadcast each process's send counts to all
 * Phase 2: Irecv / Isend based on gathered counts, then Waitall
 *
 * Time:  Θ(P)   Space: Θ(P)
 */

#include "common.h"

#define PEX_TAG 43

double pex(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate)
{
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    recvlist_init(out);

    /* ---------------------------------------------------------------- */
    /* Phase 1: exchange send counts via Alltoall                       */
    /* ---------------------------------------------------------------- */
    int *sendcounts = (int *)calloc(size, sizeof(int));  /* Θ(P) space */
    int *recvcounts = (int *)malloc(size * sizeof(int));

    for (int i = 0; i < nl->ndests; i++)
        sendcounts[nl->dests[i]] = msg_size;

    MPI_Barrier(comm);
    double t0 = wtime();

    MPI_Alltoall(sendcounts, 1, MPI_INT,
                 recvcounts, 1, MPI_INT, comm);

    /* ---------------------------------------------------------------- */
    /* Phase 2: post receives (sized by recvcounts), then sends         */
    /* ---------------------------------------------------------------- */
    /* Count how many non-zero incoming messages */
    int n_recv = 0;
    for (int r = 0; r < size; r++) if (recvcounts[r] > 0) n_recv++;

    MPI_Request *recv_reqs = (MPI_Request *)malloc((n_recv ? n_recv : 1) * sizeof(MPI_Request));
    int         *recv_srcs = (int *)        malloc((n_recv ? n_recv : 1) * sizeof(int));
    char       **recv_bufs = (char **)      malloc((n_recv ? n_recv : 1) * sizeof(char *));
    int ri = 0;

    for (int r = 0; r < size; r++) {
        if (recvcounts[r] > 0) {
            recv_bufs[ri] = (char *)malloc(recvcounts[r]);
            recv_srcs[ri] = r;
            MPI_Irecv(recv_bufs[ri], recvcounts[r], MPI_BYTE,
                      r, PEX_TAG, comm, &recv_reqs[ri]);
            ri++;
        }
    }

    /* Post sends */
    int         n_send    = nl->ndests;
    MPI_Request *send_reqs = (MPI_Request *)malloc((n_send ? n_send : 1) * sizeof(MPI_Request));
    char       **send_bufs = (char **)      malloc((n_send ? n_send : 1) * sizeof(char *));

    for (int i = 0; i < n_send; i++) {
        send_bufs[i] = make_payload(rank, nl->dests[i], msg_size);
        MPI_Isend(send_bufs[i], msg_size, MPI_BYTE,
                  nl->dests[i], PEX_TAG, comm, &send_reqs[i]);
    }

    if (n_recv > 0) MPI_Waitall(n_recv, recv_reqs, MPI_STATUSES_IGNORE);
    if (n_send > 0) MPI_Waitall(n_send, send_reqs, MPI_STATUSES_IGNORE);

    double t1 = wtime();

    /* Collect into RecvList */
    for (int i = 0; i < n_recv; i++)
        recvlist_push(out, recv_bufs[i], recvcounts[recv_srcs[i]], recv_srcs[i]);

    /* Cleanup sends */
    for (int i = 0; i < n_send; i++) free(send_bufs[i]);
    free(send_bufs); free(send_reqs);
    free(recv_reqs); free(recv_srcs);
    /* recv_bufs entries now owned by RecvList; free the pointer array */
    free(recv_bufs);
    free(sendcounts); free(recvcounts);

    if (do_validate)
        validate(n_send, out->count, comm);

    return t1 - t0;
}
