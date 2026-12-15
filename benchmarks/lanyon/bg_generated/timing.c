/* One clock around a batch of independent complete solves. */
#ifdef __linux__
#define _GNU_SOURCE 1
#endif
#include "burgers_internal.h"
#include <stdint.h>
#include <time.h>

typedef struct {
    ck_burgers_info plan;
    double scale;
    double mass;
    uintptr_t address;
} result;

__attribute__((noinline))
int bg_fresh(burgers_euler update, const ck_burgers_config *cfg,
             const double *initial, double *out, result *r)
{
    ck_burgers_plan *p = NULL;
    int code = burgers_create(cfg, &p, update);
    if (code != CK_BURGERS_OK)
        return code;
    r->plan = p->info;
    r->scale = p->scale;
    r->address = (uintptr_t)p->euler;
    code = p->euler == update ? (int)ck_burgers_solve(p, initial, out) : -1;
    r->mass = ck_burgers_boundary_mass(p);
    ck_burgers_plan_destroy(p);
    return code;
}

int bg_time(burgers_euler update, const ck_burgers_config *cfg,
            const double *initial, double *out, result *r, uint64_t *duration)
{
    struct timespec t0, t1;
    if (clock_gettime(CLOCK_MONOTONIC_RAW, &t0))
        return -2;
    for (size_t k = 0; k < 128; k++) {
        int code = bg_fresh(update, cfg, initial + k * cfg->cells, out + k * cfg->cells, r + k);
        if (code)
            return code;
    }
    if (clock_gettime(CLOCK_MONOTONIC_RAW, &t1))
        return -2;
    const int64_t ns = (t1.tv_sec - t0.tv_sec) * INT64_C(1000000000) + t1.tv_nsec - t0.tv_nsec;
    if (ns <= 0)
        return -2;
    *duration = (uint64_t)ns;
    return 0;
}
