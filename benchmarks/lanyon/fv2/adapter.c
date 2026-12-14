#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <time.h>

#include "fv2_internal.h"

void fv2_lanyon_rotation(ck_fv2_plan *, const double *, double *);
void fv2_lanyon_diffusion(ck_fv2_plan *, const double *, double *);

ck_fv2_status compare_create(int method, const ck_fv2_config *config, ck_fv2_plan **out)
{
    if (method == 0) {
        return ck_fv2_plan_create(config, out);
    }
    if (method != 1 || config == NULL) {
        return CK_FV2_INVALID;
    }
    return fv2_create(config, out, config->angular_velocity == 0.0 ?
                      fv2_lanyon_diffusion : fv2_lanyon_rotation);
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
ck_fv2_status compare_sample(int method, int reuse, size_t pairs, const ck_fv2_config *config,
                             const double *input, const double *other, const double *warm,
                             double *output, double *out_other, uint64_t *duration)
{
    if ((reuse != 0 && reuse != 1) || !pairs || !duration) {
        return CK_FV2_INVALID;
    }
    const double *inputs[] = {input, other};
    double *outputs[] = {output, out_other};
    ck_fv2_plan *plan = NULL;
    ck_fv2_status status = CK_FV2_OK;
    if (reuse) {
        status = compare_create(method, config, &plan);
        if (!status) {
            status = ck_fv2_solve(plan, warm, out_other);
        }
        if (status) {
            ck_fv2_plan_destroy(plan);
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
                status = ck_fv2_solve(plan, inputs[field], outputs[field]);
            }
            if (!reuse) {
                ck_fv2_plan_destroy(plan);
                plan = NULL;
            }
        }
    }
    const uint64_t finish = now_ns();
    ck_fv2_plan_destroy(plan);
    if (status) {
        return status;
    }
    if (start == 0 || finish <= start) {
        return CK_FV2_INVALID;
    }
    *duration = finish - start;
    return CK_FV2_OK;
}
