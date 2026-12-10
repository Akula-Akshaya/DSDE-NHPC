/* pcx.c — PCX (Personalized Census) for DSDE
 *
 * Phase 1: MPI_Reduce_scatter to give each rank its incoming msg count
 * Phase 2: Isend all data; probe+receive exactly that many messages
 *
 * Time:  Θ(P)   Space: Θ(P)
 */

#include "common.h"

#define PCX_TAG 44

double pcx(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate)
{
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    recvlist_init(out);

    /* ---------------------------------------------------------------- */
    /* Phase 1: build a P-element contribution vector                  */
    /* sendvec[r] = 1 if I will send to rank r, else 0                 */
    /* Reduce_scatter gives each rank r the sum over all senders        */
    /* ---------------------------------------------------------------- */
    int *sendvec  = (int *)calloc(size, sizeof(int));
    int *recvcnt_per_rank = (int *)malloc(size * sizeof(int));
    for (int i = 0; i < nl->ndests; i++)
        sendvec[nl->dests[i]] = 1;

    /* recvcounts_rs[r] = 1 for all r  (each rank gets 1 int result)  */
    int *recvcounts_rs = (int *)malloc(size * sizeof(int));
    for (int r = 0; r < size; r++) recvcounts_rs[r] = 1;

    int my_incoming_count = 0;  /* result: how many msgs will arrive   */

    MPI_Barrier(comm);
    double t0 = wtime();

    MPI_Reduce_scatter(sendvec, &my_incoming_count, recvcounts_rs,
                       MPI_INT, MPI_SUM, comm);

    /* ---------------------------------------------------------------- */
    /* Phase 2: post nonblocking sends; wildcard-probe for incoming     */
    /* ---------------------------------------------------------------- */
    int         n_send    = nl->ndests;
    MPI_Request *send_reqs = (MPI_Request *)malloc((n_send ? n_send : 1) * sizeof(MPI_Request));
    char       **send_bufs = (char **)      malloc((n_send ? n_send : 1) * sizeof(char *));

    for (int i = 0; i < n_send; i++) {
        send_bufs[i] = make_payload(rank, nl->dests[i], msg_size);
        MPI_Isend(send_bufs[i], msg_size, MPI_BYTE,
                  nl->dests[i], PCX_TAG, comm, &send_reqs[i]);
    }

    /* Blocking probe loop for exactly my_incoming_count messages      */
    for (int r = 0; r < my_incoming_count; r++) {
        MPI_Status status;
        MPI_Probe(MPI_ANY_SOURCE, PCX_TAG, comm, &status);
        int count;
        MPI_Get_count(&status, MPI_BYTE, &count);
        char *rbuf = (char *)malloc(count > 0 ? count : 1);
        MPI_Recv(rbuf, count, MPI_BYTE,
                 status.MPI_SOURCE, PCX_TAG, comm, MPI_STATUS_IGNORE);
        recvlist_push(out, rbuf, count, status.MPI_SOURCE);
    }

    if (n_send > 0) MPI_Waitall(n_send, send_reqs, MPI_STATUSES_IGNORE);

    double t1 = wtime();

    for (int i = 0; i < n_send; i++) free(send_bufs[i]);
    free(send_bufs); free(send_reqs);
    free(sendvec); free(recvcounts_rs); free(recvcnt_per_rank);

    if (do_validate)
        validate(n_send, out->count, comm);

    return t1 - t0;
}
