/* benchmark.c -- Microbenchmark harness for DSDE protocols
 *
 * Runs PEX, PCX, RSX, NBX on identical communication patterns for given
 * (P, k, msg_size, d) parameters.
 * Outputs CSV lines to stdout:
 *   algo,P,k,msg_size,d,rep,time_sec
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

static void usage(const char *prog) {
    fprintf(stderr,
        "Usage: mpirun -n P %s -k K -m M [-d D] [-r R] [-w W] [-v] [-s SEED]\n"
        "  -k K    target mean out-degree (1 <= K <= P-1, default 4)\n"
        "  -m M    message size in bytes (default 64)\n"
        "  -d D    Zipf/power-law irregularity exponent (0 = uniform, default 0)\n"
        "  -r R    timed repetitions per protocol (default 10)\n"
        "  -w W    warm-up repetitions per protocol (default 1)\n"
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

    if (k < 1) k = 1;
    if (k > size - 1) k = size - 1;
    if (msg_size < 1) msg_size = 1;
    if (d < 0.0) d = 0.0;
    if (reps < 1) reps = 1;
    if (warmups < 0) warmups = 0;

    if (rank == 0) {
        printf("algo,P,k,msg_size,d,rep,time_sec\n");
    }

#define RUN_ALGO(name, fn)                                                     \
    do {                                                                       \
        /* Warm-up rounds (untimed) */                                         \
        for (int w = 0; w < warmups; w++) {                                    \
            NeighbourList nl = gen_neighbours(rank, size, k, d,                \
                                              (unsigned long)(seed - 1 - w));  \
            RecvList out;                                                      \
            (void)fn(&nl, msg_size, MPI_COMM_WORLD, &out, 0);                  \
            recvlist_free(&out);                                               \
            free(nl.dests);                                                    \
        }                                                                      \
        /* Timed repetitions with identical communication pattern across algos */ \
        for (int rep = 0; rep < reps; rep++) {                                 \
            NeighbourList nl = gen_neighbours(rank, size, k, d,                \
                                              (unsigned long)(seed + (long)rep * size)); \
            RecvList out;                                                      \
            double t = fn(&nl, msg_size, MPI_COMM_WORLD, &out, do_val);        \
            double tmax = 0.0;                                                 \
            MPI_Reduce(&t, &tmax, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);  \
            if (rank == 0) {                                                   \
                printf("%s,%d,%d,%d,%.4f,%d,%.9f\n",                           \
                       name, size, k, msg_size, d, rep, tmax);                 \
                fflush(stdout);                                                \
            }                                                                  \
            recvlist_free(&out);                                               \
            free(nl.dests);                                                    \
        }                                                                      \
    } while (0)

    RUN_ALGO("PEX", pex);
    RUN_ALGO("PCX", pcx);
    RUN_ALGO("RSX", rsx);
    RUN_ALGO("NBX", nbx);

#undef RUN_ALGO

    MPI_Finalize();
    return 0;
}
