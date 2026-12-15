/* Benchmark boundary. Use a single opaque call site for all plain solvers. */
#ifdef __linux__
#define _GNU_SOURCE 1
#endif
#include "viscous_grids.h"
#include <stdint.h>
#include <time.h>

typedef __typeof__(&ck_viscous_grids_solve) plain_solver;

int ck_viscous_grids_measure(plain_solver solve, const ck_viscous_grids_config *cfg,
                            const double *initial, double *output,
                            ck_viscous_grids_stats *stats, uint64_t *elapsed_ns)
{
    struct timespec start, finish;
    if (!solve || !elapsed_ns)
        return -1;
    *elapsed_ns = 0;
    if (clock_gettime(CLOCK_MONOTONIC_RAW, &start) != 0)
        return -1;
    const int status = solve(cfg, initial, output, stats, NULL, NULL);
    if (clock_gettime(CLOCK_MONOTONIC_RAW, &finish) != 0)
        return -1;
    const int64_t ns = (finish.tv_sec - start.tv_sec) * INT64_C(1000000000)
                       + (finish.tv_nsec - start.tv_nsec);
    if (ns <= 0)
        return -1;
    *elapsed_ns = (uint64_t)ns;
    return status;
}
