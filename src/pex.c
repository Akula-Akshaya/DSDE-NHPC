/* pex.c -- PEX (Personalized Exchange) for DSDE
 *
 * Phase 1: MPI_Alltoall to exchange send sizes with all processes
 * Phase 2: Post MPI_Irecv for nonzero counts, MPI_Isend for outgoing data,
 *          and MPI_Waitall for completion.
 *
 * Time:  Theta(P)   Space: Theta(P)
 *
 * `out` must be initialised by the caller (recvlist_init) before the call;
 * all receive storage is allocated outside the timed region.
 */

#include "common.h"

#define PEX_TAG 43

double pex(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate)
{
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    int n_send = nl->ndests;

    /* Pre-allocate protocol metadata & send payloads before timing */
    int *sendcounts = (int *)calloc((size_t)size, sizeof(int));
    int *recvcounts = (int *)malloc((size_t)size * sizeof(int));
    MPI_Request *recv_reqs = (MPI_Request *)malloc((size_t)size * sizeof(MPI_Request));
    int *recv_srcs = (int *)malloc((size_t)size * sizeof(int));
    char **recv_bufs = (char **)malloc((size_t)size * sizeof(char *));
    if (!sendcounts || !recvcounts || !recv_reqs || !recv_srcs || !recv_bufs) {
        fprintf(stderr, "pex: malloc failed\n");
        MPI_Abort(comm, 1);
    }
    for (int i = 0; i < n_send; i++) {
        sendcounts[nl->dests[i]] = msg_size;
    }

    MPI_Request *send_reqs = (MPI_Request *)malloc(
        (size_t)(n_send > 0 ? n_send : 1) * sizeof(MPI_Request));
    char **send_bufs = (char **)malloc(
        (size_t)(n_send > 0 ? n_send : 1) * sizeof(char *));
    if (!send_reqs || !send_bufs) {
        fprintf(stderr, "pex: malloc failed\n");
        MPI_Abort(comm, 1);
    }
    for (int i = 0; i < n_send; i++) {
        send_bufs[i] = make_payload(rank, nl->dests[i], msg_size);
    }

    MPI_Barrier(comm);
    double t0 = wtime();

    /* Phase 1: Personalized exchange of message sizes */
    MPI_Alltoall(sendcounts, 1, MPI_INT,
                 recvcounts, 1, MPI_INT, comm);

    /* Phase 2: Post nonblocking receives for nonzero incoming counts,
     * each into a preallocated slot */
    int n_recv = 0;
    for (int r = 0; r < size; r++) {
        if (recvcounts[r] > 0) {
            recv_bufs[n_recv] = recvlist_at(out, n_recv);
            recv_srcs[n_recv] = r;
            MPI_Irecv(recv_bufs[n_recv], recvcounts[r], MPI_BYTE,
                      r, PEX_TAG, comm, &recv_reqs[n_recv]);
            n_recv++;
        }
    }

    /* Post nonblocking sends */
    for (int i = 0; i < n_send; i++) {
        MPI_Isend(send_bufs[i], msg_size, MPI_BYTE,
                  nl->dests[i], PEX_TAG, comm, &send_reqs[i]);
    }

    if (n_recv > 0) MPI_Waitall(n_recv, recv_reqs, MPI_STATUSES_IGNORE);
    if (n_send > 0) MPI_Waitall(n_send, send_reqs, MPI_STATUSES_IGNORE);

    double t1 = wtime();

    /* Register received messages (outside the timed region) */
    for (int i = 0; i < n_recv; i++) {
        recvlist_push(out, recv_bufs[i], recvcounts[recv_srcs[i]], recv_srcs[i]);
    }

    for (int i = 0; i < n_send; i++) free(send_bufs[i]);
    free(send_bufs);
    free(send_reqs);
    free(recv_reqs);
    free(recv_srcs);
    free(recv_bufs);
    free(sendcounts);
    free(recvcounts);

    if (do_validate) {
        validate("PEX", nl, out, msg_size, comm);
    }

    return t1 - t0;
}
