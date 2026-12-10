/* benchmark.c -- Microbenchmark harness for DSDE protocols
 *
 * Runs PEX, PCX, RSX, NBX on identical communication patterns for given
 * (P, k, msg_size, d) parameters.
 * Outputs CSV lines to stdout:
 *   algo,P,k,msg_size,d,rep,time_sec
 *
 * Order and workload:
 *   - Each repetition generates ONE neighbour list, shared by all four protocols.
 *   - Within a repetition the protocols run interleaved, in an order rotated by
 *     the repetition index (rep r starts with protocol r mod 4). Machine drift is
 *     therefore spread across protocols rather than falling on one of them.
 *   - All receive storage is allocated before the timed region (recvlist_init).
 *
 * Usage:
 *   mpirun -n <P> ./benchmark -k <k> -m <msg_bytes> -d <d> -r <reps> [-w <warmups>] [-v] [-s <seed>]
 */

#include "common.h"
#include <unistd.h>

double pex(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate);
double pcx(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate);
void   rsx_init(MPI_Comm comm, RsxState *st);
void   rsx_fini(RsxState *st);
double rsx_exec(RsxState *st, NeighbourList *nl, int msg_size, MPI_Comm comm,
                RecvList *out, int do_validate);
double nbx(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate);

/* RSX needs a persistent RMA window (created once, reused across rounds).
 * Wrap rsx_exec in the same signature as pex/pcx/nbx so the driver can use it. */
static RsxState g_rsx;
static double rsx(NeighbourList *nl, int msg_size, MPI_Comm comm,
                  RecvList *out, int do_validate)
{
    return rsx_exec(&g_rsx, nl, msg_size, comm, out, do_validate);
}

typedef double (*algo_fn)(NeighbourList *, int, MPI_Comm, RecvList *, int);
static const char *ALGO_NAME[4] = {"PEX", "PCX", "RSX", "NBX"};
static algo_fn     ALGO_FN[4]   = {pex, pcx, rsx, nbx};

static void usage(const char *prog) {
    fprintf(stderr,
        "Usage: mpirun -n P %s -k K -m M [-d D] [-r R] [-w W] [-v] [-s SEED]\n"
        "  -k K    target mean out-degree (1 <= K <= P-1, required range; no clamping)\n"
        "  -m M    message size in bytes (default 64)\n"
        "  -d D    Zipf/power-law irregularity exponent (0 = uniform, default 0)\n"
        "  -r R    timed repetitions (default 10); each repetition runs all four protocols\n"
        "  -w W    warm-up repetitions (default 1)\n"
        "  -v      validate received counts, sizes, sources, and payloads\n"
        "  -s S    base random seed (default 12345)\n",
        prog);
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);

    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    if (size < 2) {
        if (rank == 0) {
            fprintf(stderr, "Error: DSDE benchmark requires at least 2 MPI processes (got %d).\n", size);
        }
        MPI_Finalize();
        return 1;
    }

    int    k        = 4;
    int    msg_size = 64;
    double d        = 0.0;
    int    reps     = 10;
    int    warmups  = 1;
    int    do_val   = 0;
    long   seed     = 12345L;

    int opt;
    while ((opt = getopt(argc, argv, "k:m:d:r:w:vs:")) != -1) {
        switch (opt) {
        case 'k': k        = atoi(optarg); break;
        case 'm': msg_size = atoi(optarg); break;
        case 'd': d        = atof(optarg); break;
        case 'r': reps     = atoi(optarg); break;
        case 'w': warmups  = atoi(optarg); break;
        case 'v': do_val   = 1;            break;
        case 's': seed     = atol(optarg); break;
        default:
            if (rank == 0) usage(argv[0]);
            MPI_Finalize();
            return 1;
        }
    }

    /* No silent clamping: out-of-range parameters are errors */
    if (k < 1 || k > size - 1) {
        if (rank == 0) {
            fprintf(stderr, "Error: k=%d must satisfy 1 <= k <= P-1 = %d (no silent clamping).\n",
                    k, size - 1);
        }
        MPI_Finalize();
        return 1;
    }
    if (msg_size < 1) msg_size = 1;
    if (d < 0.0) d = 0.0;
    if (reps < 1) reps = 1;
    if (warmups < 0) warmups = 0;

    if (rank == 0) {
        printf("algo,P,k,msg_size,d,rep,time_sec\n");
    }

    rsx_init(MPI_COMM_WORLD, &g_rsx);

    /* Warm-up rounds (untimed): all four protocols, seeds disjoint from timed seeds */
    for (int w = 0; w < warmups; w++) {
        NeighbourList nl = gen_neighbours(rank, size, k, d,
                                          (unsigned long)(seed - 1 - w));
        for (int a = 0; a < 4; a++) {
            RecvList out;
            recvlist_init(&out, size - 1, msg_size);
            (void)ALGO_FN[a](&nl, msg_size, MPI_COMM_WORLD, &out, 0);
            recvlist_free(&out);
        }
        free(nl.dests);
    }

    /* Timed repetitions: one neighbour list per repetition, four protocols on it */
    for (int rep = 0; rep < reps; rep++) {
        NeighbourList nl = gen_neighbours(rank, size, k, d,
                                          (unsigned long)(seed + (long)rep * size));
        for (int j = 0; j < 4; j++) {
            int a = (rep + j) % 4;                 /* rotated protocol order */
            RecvList out;
            recvlist_init(&out, size - 1, msg_size);   /* outside timing */
            double t = ALGO_FN[a](&nl, msg_size, MPI_COMM_WORLD, &out, do_val);
            double tmax = 0.0;
            MPI_Reduce(&t, &tmax, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
            if (rank == 0) {
                printf("%s,%d,%d,%d,%.4f,%d,%.9f\n",
                       ALGO_NAME[a], size, k, msg_size, d, rep, tmax);
                fflush(stdout);
            }
            recvlist_free(&out);
        }
        free(nl.dests);
    }

    rsx_fini(&g_rsx);
    MPI_Finalize();
    return 0;
}
