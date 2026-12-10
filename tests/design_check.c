/* design_check.c -- workload design guard for the extension sweep.
 *
 * Single process, no MPI_Init. For each skew exponent d given on the command
 * line it reports the out-degree statistics of the project's own generator
 * (common.h) at (P, k), and exits 2 if any level is unusable:
 *   - sum(out-degree) != P*k, or
 *   - a skewed level (d > 0) saturates: max out-degree == P-1, which makes
 *     that level indistinguishable from the next higher level at the top rank.
 *
 * Usage: design_check P k d [d ...]
 * Output CSV: P,k,d,cv_out,kmax_out,kmax_in,sum_ok,saturated
 */
#include "common.h"

int main(int argc, char **argv)
{
    if (argc < 4) {
        fprintf(stderr, "usage: design_check P k d [d ...]\n");
        return 1;
    }

    int P = atoi(argv[1]);
    int k = atoi(argv[2]);
    if (P < 2 || k < 1 || k > P - 1) {
        fprintf(stderr, "design_check: need P >= 2 and 1 <= k <= P-1 (got P=%d k=%d)\n", P, k);
        return 1;
    }

    const unsigned long seed = 12345UL;   /* same seed as benchmark.c default */
    int rc = 0;

    printf("P,k,d,cv_out,kmax_out,kmax_in,sum_ok,saturated\n");
    for (int a = 3; a < argc; a++) {
        double d = atof(argv[a]);

        int *deg = (int *)malloc((size_t)P * sizeof(int));
        int *indeg = (int *)calloc((size_t)P, sizeof(int));
        if (!deg || !indeg) {
            fprintf(stderr, "design_check: malloc failed\n");
            return 1;
        }

        compute_degree_vector(P, k, d, seed, deg);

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

        /* In-degree from the same neighbour lists the benchmark will use */
        for (int me = 0; me < P; me++) {
            NeighbourList nl = gen_neighbours(me, P, k, d, seed);
            for (int i = 0; i < nl.ndests; i++) indeg[nl.dests[i]]++;
            free(nl.dests);
        }
        int imax = 0;
        for (int i = 0; i < P; i++) if (indeg[i] > imax) imax = indeg[i];

        int sum_ok    = (sum == (long)P * k);
        int saturated = (d > 0.0 && mx >= P - 1);
        if (!sum_ok || saturated) rc = 2;

        printf("%d,%d,%.2f,%.4f,%d,%d,%d,%d\n",
               P, k, d, cv, mx, imax, sum_ok, saturated);

        free(deg);
        free(indeg);
    }
    return rc;
}
