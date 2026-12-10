/* benchmark.c — Microbenchmark harness for DSDE protocols
 *
 * Runs PEX, PCX, RSX, NBX for given (k, msg_size, d) parameters.
 * Outputs CSV lines to stdout:
 *   algo,P,k,msg_size,d,rep,time_sec
 *
 * Usage:
 *   mpirun -n <P> ./benchmark -k <k> -m <msg_bytes> -d <d> -r <reps> [-v]
 *
 * Options:
 *   -k  integer   neighbourhood size (out-degree, exact for d=0)
 *   -m  integer   message size in bytes (default 64)
 *   -d  float     irregularity shape parameter (0 = uniform, >0 = Pareto)
 *   -r  integer   number of repetitions per algorithm (default 10)
 *   -v            validate correctness (rank 0 prints OK/FAIL)
 *   -s  integer   base random seed (default 12345)
 *
 * Compile:
 *   mpicc -O2 -o benchmark benchmark.c pex.c pcx.c rsx.c nbx.c -lm
 */

#include "common.h"
#include <unistd.h>

/* Forward declarations */
double pex(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate);
double pcx(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate);
double rsx(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate);
double nbx(NeighbourList *nl, int msg_size, MPI_Comm comm,
           RecvList *out, int do_validate);

/* ------------------------------------------------------------------ */
/* Print usage                                                          */
/* ------------------------------------------------------------------ */
static void usage(const char *prog) {
    fprintf(stderr,
        "Usage: mpirun -n P %s -k K -m M [-d D] [-r R] [-v] [-s SEED]\n"
        "  -k K    neighbourhood size (default 4)\n"
        "  -m M    message size in bytes (default 64)\n"
        "  -d D    Pareto shape for irregularity (default 0 = uniform)\n"
        "  -r R    repetitions per algo (default 10)\n"
        "  -v      validate (slow for large P)\n"
        "  -s S    base random seed (default 12345)\n",
        prog);
}

/* ------------------------------------------------------------------ */
/* Main                                                                 */
/* ------------------------------------------------------------------ */
int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);

    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    /* Defaults */
    int    k        = 4;
    int    msg_size = 64;
    double d        = 0.0;
    int    reps     = 10;
    int    validate = 0;
    long   seed     = 12345L;

    /* Parse arguments */
    int opt;
    while ((opt = getopt(argc, argv, "k:m:d:r:vs:")) != -1) {
        switch (opt) {
        case 'k': k        = atoi(optarg); break;
        case 'm': msg_size = atoi(optarg); break;
        case 'd': d        = atof(optarg); break;
        case 'r': reps     = atoi(optarg); break;
        case 'v': validate = 1;            break;
        case 's': seed     = atol(optarg); break;
        default:
            if (rank == 0) usage(argv[0]);
            MPI_Finalize(); return 1;
        }
    }

    if (k < 1) k = 1;
    if (k > size - 1) k = size - 1;
    if (msg_size < 1) msg_size = 1;
    if (reps < 1)     reps = 1;

    /* Print CSV header from rank 0 */
    if (rank == 0)
        printf("algo,P,k,msg_size,d,rep,time_sec\n");

    /* ---------------------------------------------------------------- */
    /* Define benchmark runner                                           */
    /* ---------------------------------------------------------------- */
#define RUN_ALGO(name, fn)                                               \
    do {                                                                 \
        for (int rep = 0; rep < reps; rep++) {                          \
            /* Generate fresh neighbour list each repetition */          \
            NeighbourList nl = gen_neighbours(rank, size, k, d,         \
                                              seed + (long)rep*size);   \
            MPI_Barrier(MPI_COMM_WORLD);                                 \
            RecvList out;                                                \
            double t = fn(&nl, msg_size, MPI_COMM_WORLD, &out,         \
                          validate);                                     \
            /* Gather max time across all ranks */                       \
            double tmax = 0.0;                                           \
            MPI_Reduce(&t, &tmax, 1, MPI_DOUBLE, MPI_MAX, 0,           \
                       MPI_COMM_WORLD);                                  \
            if (rank == 0)                                               \
                printf("%s,%d,%d,%d,%.4f,%d,%.9f\n",                   \
                       name, size, k, msg_size, d, rep, tmax);         \
            fflush(stdout);                                              \
            recvlist_free(&out);                                         \
            free(nl.dests);                                              \
        }                                                                \
    } while (0)

    RUN_ALGO("PEX", pex);
    RUN_ALGO("PCX", pcx);
    RUN_ALGO("RSX", rsx);
    RUN_ALGO("NBX", nbx);

#undef RUN_ALGO

    MPI_Finalize();
    return 0;
}
