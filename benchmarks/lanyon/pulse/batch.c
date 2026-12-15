/* Shared timing boundary for three runtime update functions. */
#ifdef __linux__
#define _GNU_SOURCE 1
#endif
#include "wave1_internal.h"
#include <stdint.h>
#include <time.h>

typedef struct {
    size_t steps;
    double dx, dt, scale, predictor;
    int status;
    uintptr_t update;
} outcome;

typedef int (*solve_fn)(wave1_update, const ck_wave1_config *, const double *, double *, outcome *);

__attribute__((noinline)) int ck_pulse_once(wave1_update update, const ck_wave1_config *config,
                                           const double *input, double *output, outcome *row)
{
    ck_wave1_plan *plan = NULL;
    row->status = wave1_create(config, &plan, update);
    if (row->status != CK_WAVE1_OK)
        return row->status;
    row->update = (uintptr_t)plan->update;
    row->steps = plan->info.steps;
    row->dx = plan->info.dx;
    row->dt = plan->info.dt;
    row->scale = plan->scale;
    row->predictor = plan->predictor;
    row->status = plan->update == update ? (int)ck_wave1_solve(plan, input, output) : -1;
    ck_wave1_plan_destroy(plan);
    return row->status;
}

int ck_pulse_batch(solve_fn solve, wave1_update update, const ck_wave1_config *config,
                   const double *input, double *output, outcome *rows, uint64_t *elapsed)
{
    if (!solve || !update || !config || !input || !output || !rows || !elapsed ||
        !config->cells || config->cells > SIZE_MAX / 512 / sizeof(double))
        return -1;
    *elapsed = 0;
    struct timespec start, end;
    if (clock_gettime(CLOCK_MONOTONIC_RAW, &start))
        return -1;
    int status = 0;
    for (size_t i = 0; i < 512; ++i) {
        const size_t offset = i * config->cells;
        status = solve(update, config, input + offset, output + offset, rows + i);
        if (status)
            break;
    }
    if (clock_gettime(CLOCK_MONOTONIC_RAW, &end))
        return -1;
    int64_t ns = (end.tv_sec - start.tv_sec) * INT64_C(1000000000) + end.tv_nsec - start.tv_nsec;
    if (ns <= 0)
        return -1;
    *elapsed = (uint64_t)ns;
    return status;
}
