/* nbx.c -- NBX (Nonblocking Consensus) for DSDE
 *
 * Algorithm 2 from: Hoefler, Siebert, Lumsdaine -- PPoPP 2010
 *   "Scalable Communication Protocols for Dynamic Sparse Data Exchange"
 *
 * Uses: MPI_Issend, MPI_Iprobe, MPI_Ibarrier (MPI-3.1)
 *
 * Time:  Theta(log P)   Space: Theta(1) per process
 *
 * `out` must be initialised by the caller (recvlist_init) before the call;
 * all receive storage is allocated outside the timed region.
 */

#include "common.h"

#define NBX_TAG 42

double nbx(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate)
{
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    int n_send = nl->ndests;

    /* Pre-allocate send requests & payloads before timing (fair with PEX/PCX/RSX) */
    MPI_Request *send_reqs = (MPI_Request *)malloc(
        (size_t)(n_send > 0 ? n_send : 1) * sizeof(MPI_Request));
    char **send_bufs = (char **)malloc(
        (size_t)(n_send > 0 ? n_send : 1) * sizeof(char *));
    if (!send_reqs || !send_bufs) {
        fprintf(stderr, "nbx: malloc failed\n");
        MPI_Abort(comm, 1);
    }
    for (int i = 0; i < n_send; i++) {
        send_bufs[i] = make_payload(rank, nl->dests[i], msg_size);
    }

    MPI_Barrier(comm);
    double t0 = wtime();

    /* Algorithm 2 lines 1-4: initialize state and start nonblocking synchronous sends */
    int done       = 0;
    int barr_act   = 0;
    int sends_done = (n_send == 0) ? 1 : 0;
    MPI_Request barrier_req = MPI_REQUEST_NULL;

    for (int i = 0; i < n_send; i++) {
        MPI_Issend(send_bufs[i], msg_size, MPI_BYTE,
                   nl->dests[i], NBX_TAG, comm, &send_reqs[i]);
    }

    /* Algorithm 2 lines 5-15: event loop */
    while (!done) {
        MPI_Status probe_status;
        int flag = 0;
        MPI_Iprobe(MPI_ANY_SOURCE, NBX_TAG, comm, &flag, &probe_status);
        if (flag) {
            int count = 0;
            MPI_Get_count(&probe_status, MPI_BYTE, &count);
            char *rbuf = recvlist_at(out, out->count);   /* preallocated slot */
            MPI_Recv(rbuf, count, MPI_BYTE,
                     probe_status.MPI_SOURCE, NBX_TAG, comm,
                     MPI_STATUS_IGNORE);
            recvlist_push(out, rbuf, count, probe_status.MPI_SOURCE);
        }

        if (barr_act) {
            int comp = 0;
            MPI_Test(&barrier_req, &comp, MPI_STATUS_IGNORE);
            if (comp) done = 1;
        } else {
            if (!sends_done) {
                MPI_Testall(n_send, send_reqs, &sends_done, MPI_STATUSES_IGNORE);
            }
            if (sends_done) {
                MPI_Ibarrier(comm, &barrier_req);
                barr_act = 1;
            }
        }
    }

    double t1 = wtime();

    for (int i = 0; i < n_send; i++) free(send_bufs[i]);
    free(send_bufs);
    free(send_reqs);

    if (do_validate) {
        validate("NBX", nl, out, msg_size, comm);
    }

    return t1 - t0;
}
