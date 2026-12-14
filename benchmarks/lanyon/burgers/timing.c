#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <time.h>

#include "burgers_internal.h"

double burgers_lanyon_euler(ck_burgers_plan *, const double *, double *);

ck_burgers_status compare_create(int method, const ck_burgers_config *config, ck_burgers_plan **out)
{
    if (method == 0) {
        return ck_burgers_plan_create(config, out);
    }
    if (method != 1 || config == NULL) {
        return CK_BURGERS_INVALID;
    }
    return burgers_create(config, out, burgers_lanyon_euler);
}

static uint64_t now_ns(void)
{
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) {
        return 0;
    }
    return (uint64_t)ts.tv_sec * 1000000000 + (uint64_t)ts.tv_nsec;
}

/* A reused block begins after allocation and a solve with an input separate
 * from the timed pair. Finish both output fields and return them to the caller. */
ck_burgers_status compare_sample(int method, int reuse, size_t pairs, const ck_burgers_config *config,
                             const double *input, const double *other, const double *warm,
                             double *output, double *out_other, uint64_t *duration)
{
    if ((reuse != 0 && reuse != 1) || !pairs || !duration) {
        return CK_BURGERS_INVALID;
    }
    const double *inputs[] = {input, other};
    double *outputs[] = {output, out_other};
    ck_burgers_plan *plan = NULL;
    ck_burgers_status status = CK_BURGERS_OK;
    if (reuse) {
        status = compare_create(method, config, &plan);
        if (!status) {
            status = ck_burgers_solve(plan, warm, out_other);
        }
        if (status) {
            ck_burgers_plan_destroy(plan);
            return status;
        }
    }

    const uint64_t start = now_ns();
    for (size_t pair = 0; pair < pairs && !status; ++pair) {
        for (size_t field = 0; field < 2 && !status; ++field) {
            if (!reuse) {
                status = compare_create(method, config, &plan);
            }
            if (!status) {
                status = ck_burgers_solve(plan, inputs[field], outputs[field]);
            }
            if (!reuse) {
                ck_burgers_plan_destroy(plan);
                plan = NULL;
            }
        }
    }
    const uint64_t finish = now_ns();
    ck_burgers_plan_destroy(plan);
    if (status) {
        return status;
    }
    if (start == 0 || finish <= start) {
        return CK_BURGERS_INVALID;
    }
    *duration = finish - start;
    return CK_BURGERS_OK;
}
