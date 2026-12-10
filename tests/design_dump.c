/* design_dump.c -- per-round workload audit for the v2 local sweep.
 *
 * Single process, no MPI_Init. Mirrors the benchmark's seed schedule:
 * timed round `rep` uses seed + rep*P (src/benchmark.c). For every round it
 * checks the generator's out-degree vector and the in-degree implied by the
 * neighbour lists that every rank would build, and records the maxima.
 *
 * Usage: design_dump P k d reps seed
 * Output CSV (one line per round):
 *   rep,P,k,d,sum_ok,kout_max,kin_max,cv_out,count_mismatch
 * count_mismatch = number of ranks whose neighbour-list length differs from
 * the generator's out-degree (must be 0).
 * Round 0 per-rank out/in-degree vectors are written to stderr.
 */
#include "common.h"

int main(int argc, char **argv)
{
    if (argc < 6) {
        fprintf(stderr, "usage: design_dump P k d reps seed\n");
        return 1;
    }
    int P = atoi(argv[1]);
    int k = atoi(argv[2]);
    double d = atof(argv[3]);
    int reps = atoi(argv[4]);
    unsigned long seed = strtoul(argv[5], NULL, 10);

    if (P < 2 || k < 1 || k > P - 1 || reps < 1) {
        fprintf(stderr, "design_dump: need P>=2, 1<=k<=P-1, reps>=1\n");
        return 1;
    }

    int *deg   = (int *)malloc((size_t)P * sizeof(int));
    int *indeg = (int *)malloc((size_t)P * sizeof(int));
    if (!deg || !indeg) {
        fprintf(stderr, "design_dump: malloc failed\n");
        return 1;
    }

    int rc = 0;
    printf("rep,P,k,d,sum_ok,kout_max,kin_max,cv_out,count_mismatch\n");
    for (int rep = 0; rep < reps; rep++) {
        unsigned long s = seed + (unsigned long)rep * (unsigned long)P;
        compute_degree_vector(P, k, d, s, deg);

        long sum = 0;
        int mx = 0;
        for (int i = 0; i < P; i++) {
            sum += deg[i];
            if (deg[i] > mx) mx = deg[i];
        }
        double mean = (double)sum / P;
        double var = 0.0;
        for (int i = 0; i < P; i++) var += (deg[i] - mean) * (deg[i] - mean);
        double cv = (mean > 0.0) ? sqrt(var / P) / mean : 0.0;

        for (int i = 0; i < P; i++) indeg[i] = 0;
        int mismatch = 0;
        for (int me = 0; me < P; me++) {
            NeighbourList nl = gen_neighbours(me, P, k, d, s);
            if (nl.ndests != deg[me]) mismatch++;
            for (int i = 0; i < nl.ndests; i++) indeg[nl.dests[i]]++;
            free(nl.dests);
        }
        int imax = 0;
        for (int i = 0; i < P; i++) if (indeg[i] > imax) imax = indeg[i];

        int sum_ok = (sum == (long)P * k);
        if (!sum_ok || mismatch) rc = 2;

        printf("%d,%d,%d,%.2f,%d,%d,%d,%.4f,%d\n",
               rep, P, k, d, sum_ok, mx, imax, cv, mismatch);

        if (rep == 0) {
            fprintf(stderr, "round0 seed=%lu\n", s);
            for (int i = 0; i < P; i++)
                fprintf(stderr, "rank %d out=%d in=%d\n", i, deg[i], indeg[i]);
        }
    }
    free(deg);
    free(indeg);
    return rc;
}
