/* pcx.c -- PCX (Personalized Census) for DSDE
 *
 * Phase 1: MPI_Reduce_scatter to compute each rank's incoming message count
 * Phase 2: Post MPI_Isend for all data, then probe+receive exactly s_i msgs
 *
 * Time:  Theta(P)   Space: Theta(P)
 *
 * `out` must be initialised by the caller (recvlist_init) before the call;
 * all receive storage is allocated outside the timed region.
 */

#include "common.h"

#define PCX_TAG 44

double pcx(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate)
{
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    int n_send = nl->ndests;

    /* Pre-allocate protocol metadata & send payloads before timing */
    int *sendvec       = (int *)calloc((size_t)size, sizeof(int));
    int *recvcounts_rs = (int *)malloc((size_t)size * sizeof(int));
    if (!sendvec || !recvcounts_rs) {
        fprintf(stderr, "pcx: malloc failed\n");
        MPI_Abort(comm, 1);
    }
    for (int i = 0; i < n_send; i++) {
        sendvec[nl->dests[i]] = 1;
    }
    for (int r = 0; r < size; r++) {
        recvcounts_rs[r] = 1;
    }

    MPI_Request *send_reqs = (MPI_Request *)malloc(
        (size_t)(n_send > 0 ? n_send : 1) * sizeof(MPI_Request));
    char **send_bufs = (char **)malloc(
        (size_t)(n_send > 0 ? n_send : 1) * sizeof(char *));
    if (!send_reqs || !send_bufs) {
        fprintf(stderr, "pcx: malloc failed\n");
        MPI_Abort(comm, 1);
    }
    for (int i = 0; i < n_send; i++) {
        send_bufs[i] = make_payload(rank, nl->dests[i], msg_size);
    }

    int my_incoming_count = 0;

    MPI_Barrier(comm);
    double t0 = wtime();

    /* Phase 1: Personalized census via Reduce_scatter */
    MPI_Reduce_scatter(sendvec, &my_incoming_count, recvcounts_rs,
                       MPI_INT, MPI_SUM, comm);

    /* Phase 2: Post nonblocking sends; wildcard-probe for incoming */
    for (int i = 0; i < n_send; i++) {
        MPI_Isend(send_bufs[i], msg_size, MPI_BYTE,
                  nl->dests[i], PCX_TAG, comm, &send_reqs[i]);
    }

    for (int r = 0; r < my_incoming_count; r++) {
        MPI_Status status;
        MPI_Probe(MPI_ANY_SOURCE, PCX_TAG, comm, &status);
        int count = 0;
        MPI_Get_count(&status, MPI_BYTE, &count);
        char *rbuf = recvlist_at(out, out->count);   /* preallocated slot */
        MPI_Recv(rbuf, count, MPI_BYTE,
                 status.MPI_SOURCE, PCX_TAG, comm, MPI_STATUS_IGNORE);
        recvlist_push(out, rbuf, count, status.MPI_SOURCE);
    }

    if (n_send > 0) MPI_Waitall(n_send, send_reqs, MPI_STATUSES_IGNORE);

    double t1 = wtime();

    for (int i = 0; i < n_send; i++) free(send_bufs[i]);
    free(send_bufs);
    free(send_reqs);
    free(sendvec);
    free(recvcounts_rs);

    if (do_validate) {
        validate("PCX", nl, out, msg_size, comm);
    }

    return t1 - t0;
}
