#include "dg2.h"

#include <stdint.h>
#include <time.h>

typedef ck_dg2_status (*solve_fn)(const ck_dg2_config *, const double *, double *, double *, size_t);

double dg2_measure(solve_fn solve, const ck_dg2_config *config, const double *initial,
                   double *output, double *workspace, size_t workspace_values,
                   volatile uint64_t *sweep, size_t sweep_words)
{
    if (sweep_words != 0) {
        for (size_t k = 0; k < sweep_words; k += 8) {
            sweep[k] += 1;
        }
    } else if (solve(config, initial, output, workspace, workspace_values) != CK_DG2_OK) {
        return -1.0;
    }
    struct timespec start, end;
    if (clock_gettime(CLOCK_MONOTONIC, &start) != 0 ||
        solve(config, initial, output, workspace, workspace_values) != CK_DG2_OK ||
        clock_gettime(CLOCK_MONOTONIC, &end) != 0) {
        return -1.0;
    }
    return (double)(end.tv_sec - start.tv_sec) + 1.0e-9 * (double)(end.tv_nsec - start.tv_nsec);
}
