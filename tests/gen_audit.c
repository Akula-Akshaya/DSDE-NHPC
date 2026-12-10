/* Generator audit: checks the project's own common.h generator on a grid of (P, k, d, seed).
 * Verifies: sum(out-degree)==P*k, 1<=deg<=P-1 (d>0), no self-message, unique dests,
 * determinism, and reports out-degree / in-degree statistics. */
#include "common.h"

static int check_one(int P, int k, double d, unsigned long seed, double *cv_out, int *kmax, int *inmax) {
    int *deg = malloc(P * sizeof(int));
    compute_degree_vector(P, k, d, seed, deg);
    long sum = 0; int mx = 0, mn = 1 << 30;
    for (int i = 0; i < P; i++) { sum += deg[i]; if (deg[i] > mx) mx = deg[i]; if (deg[i] < mn) mn = deg[i]; }
    double mean = (double)sum / P, var = 0;
    for (int i = 0; i < P; i++) var += (deg[i] - mean) * (deg[i] - mean);
    *cv_out = (mean > 0) ? sqrt(var / P) / mean : 0;
    *kmax = mx;

    int errs = 0;
    if (sum != (long)P * k) errs++;
    if (d > 0 && (mn < 1 || mx > P - 1)) errs++;

    int *indeg = calloc(P, sizeof(int));
    for (int me = 0; me < P; me++) {
        NeighbourList nl = gen_neighbours(me, P, k, d, seed);
        if (nl.ndests != deg[me]) errs++;
        for (int i = 0; i < nl.ndests; i++) {
            int dst = nl.dests[i];
            if (dst == me) errs++;                     /* self-message */
            if (dst < 0 || dst >= P) errs++;
            indeg[dst]++;
            for (int j = 0; j < i; j++) if (nl.dests[j] == dst) errs++; /* duplicate */
        }
        /* determinism: second call identical */
        NeighbourList nl2 = gen_neighbours(me, P, k, d, seed);
        if (nl2.ndests != nl.ndests || (nl.ndests && memcmp(nl.dests, nl2.dests, nl.ndests * sizeof(int)))) errs++;
        free(nl.dests); free(nl2.dests);
    }
    long isum = 0; int imax = 0;
    for (int i = 0; i < P; i++) { isum += indeg[i]; if (indeg[i] > imax) imax = indeg[i]; }
    if (isum != sum) errs++;                             /* every sent message has one receiver */
    *inmax = imax;
    free(indeg); free(deg);
    return errs;
}

int main(void) {
    int Ps[] = {2, 3, 4, 8, 16, 32, 64};
    double ds[] = {0.0, 0.5, 1.0, 1.5, 2.0, 3.0};
    unsigned long seed = 12345UL;
    int total_err = 0, configs = 0;
    printf("P,k,d,seed,cv_out,kmax_out,kmax_in,errors\n");
    for (int pi = 0; pi < 7; pi++) {
        int P = Ps[pi];
        int kv[] = {1, 2, 4, P / 2 > 0 ? P / 2 : 1, P - 1};
        for (int ki = 0; ki < 5; ki++) {
            int k = kv[ki];
            if (k < 1 || k > P - 1) continue;
            for (int di = 0; di < 6; di++) {
                double cv; int kmax, inmax;
                int e = check_one(P, k, ds[di], seed, &cv, &kmax, &inmax);
                printf("%d,%d,%.1f,%lu,%.4f,%d,%d,%d\n", P, k, ds[di], seed, cv, kmax, inmax, e);
                total_err += e; configs++;
            }
        }
    }
    fprintf(stderr, "configs=%d total_errors=%d\n", configs, total_err);
    return total_err ? 1 : 0;
}
