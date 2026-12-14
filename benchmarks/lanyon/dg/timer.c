#include "dg1.h"

#include <time.h>

typedef ck_dg1_status (*solve_fn)(const ck_dg1_config *, const double *, double *, double *, size_t);

double dg1_measure(solve_fn solve, const ck_dg1_config *config, const double *initial,
                   double *output, double *workspace, size_t workspace_values, size_t repeats)
{
    /* Give each method the same untimed warmup and the same buffers. */
    if (repeats == 0 || solve(config, initial, output, workspace, workspace_values) != CK_DG1_OK) {
        return -1.0;
    }
    struct timespec start, end;
    if (clock_gettime(CLOCK_MONOTONIC, &start) != 0) {
        return -1.0;
    }
    for (size_t rep = 0; rep < repeats; ++rep) {
        if (solve(config, initial, output, workspace, workspace_values) != CK_DG1_OK) {
            return -1.0;
        }
    }
    if (clock_gettime(CLOCK_MONOTONIC, &end) != 0) {
        return -1.0;
    }
    const double seconds = (double)(end.tv_sec - start.tv_sec) +
                           1.0e-9 * (double)(end.tv_nsec - start.tv_nsec);
    return seconds / (double)repeats;
}
