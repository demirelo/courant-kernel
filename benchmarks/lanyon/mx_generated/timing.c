/* Shared full-solve timer. Every call allocates fresh scratch storage. */
#ifdef __linux__
#define _GNU_SOURCE 1
#endif
#include "mx2_internal.h"
#include <stdint.h>
#include <time.h>

typedef struct {
    ck_mx2_info plan;
    double scale;
    uintptr_t address;
    uint64_t ns;
} result;

__attribute__((noinline))
int mx_fresh(mx2_euler update, size_t n, double end, double target,
             const ck_mx2_state *initial, ck_mx2_state *out, result *r)
{
    ck_mx2_plan *p = NULL;
    int code = mx2_create_with_euler(n, end, target, update, &p);
    if (code != CK_MX2_OK)
        return code;
    r->plan = p->info;
    r->scale = p->scale;
    r->address = (uintptr_t)p->euler;
    code = p->euler == update ? (int)ck_mx2_solve(p, initial, out) : -1;
    ck_mx2_plan_destroy(p);
    return code;
}

int mx_time(mx2_euler update, size_t n, double end, double target,
            const ck_mx2_state *initial, ck_mx2_state *out, result *r)
{
    struct timespec t0, t1;
    if (clock_gettime(CLOCK_MONOTONIC_RAW, &t0))
        return -2;
    const int code = mx_fresh(update, n, end, target, initial, out, r);
    if (clock_gettime(CLOCK_MONOTONIC_RAW, &t1))
        return -2;
    const int64_t ns = (t1.tv_sec - t0.tv_sec) * INT64_C(1000000000) + t1.tv_nsec - t0.tv_nsec;
    if (ns <= 0)
        return -2;
    r->ns = (uint64_t)ns;
    return code;
}
