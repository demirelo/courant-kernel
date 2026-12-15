#include "pec_internal.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   FLT_EVAL_METHOD == 0, "CK PEC requires binary64 operations");

static inline void pec_reconstruct(enum pec_axis axis, ck_pec_state before, ck_pec_state center,
                                   ck_pec_state after, ck_pec_state *left, ck_pec_state *right)
{
    const ck_pec_state a = pec_characteristics(axis, before);
    const ck_pec_state b = pec_characteristics(axis, center);
    const ck_pec_state c = pec_characteristics(axis, after);
    ck_pec_state lo, hi;
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        const double dl = b.v[m] - a.v[m];
        const double dr = c.v[m] - b.v[m];
        const double half = 0.5 * (fmax(0.0, fmin(dl, dr)) + fmin(0.0, fmax(dl, dr)));
        lo.v[m] = b.v[m] - half;
        hi.v[m] = b.v[m] + half;
    }
    *left = pec_physical(axis, lo);
    *right = pec_physical(axis, hi);
}

static inline void pec_waves(enum pec_axis axis, ck_pec_state left, ck_pec_state right,
                             ck_pec_state *minus, ck_pec_state *plus)
{
    ck_pec_state jump;
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        jump.v[m] = right.v[m] - left.v[m];
    }
    const ck_pec_state flux_jump = pec_flux(axis, jump);
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        minus->v[m] = -0.5 * (jump.v[m] - flux_jump.v[m]);
        plus->v[m] = 0.5 * (jump.v[m] + flux_jump.v[m]);
    }
}

static inline ck_pec_state pec_volume(enum pec_axis axis, ck_pec_state left, ck_pec_state right)
{
    const ck_pec_state fl = pec_flux(axis, left);
    ck_pec_state fr = pec_flux(axis, right);
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        fr.v[m] -= fl.v[m];
    }
    return fr;
}

#define PEC_EULER pec_native_euler
#define PEC_RECONSTRUCT pec_reconstruct
#define PEC_WAVES pec_waves
#define PEC_VOLUME pec_volume
#include "pec_spatial.h"

ck_pec_status pec_create_with_euler(size_t n, double final_time, double cfl, pec_euler euler,
                                    ck_pec_plan **out)
{
    if (out == NULL) {
        return CK_PEC_INVALID;
    }
    *out = NULL;
    if (n < 3 || euler == NULL || n > SIZE_MAX / n) {
        return CK_PEC_INVALID;
    }
    if (!isfinite(final_time) || !isfinite(cfl)) {
        return CK_PEC_NONFINITE;
    }
    if (final_time <= 0.0 || cfl <= 0.0 || cfl > 0.4) {
        return CK_PEC_INVALID;
    }
    const size_t cells = n * n;
    /* Three grid buffers and two one-line reconstruction buffers. */
    if (cells > (SIZE_MAX / sizeof(ck_pec_state) - 2 * n) / 3) {
        return CK_PEC_INVALID;
    }
    const double inverse_width = 0.5 * (double)n;
    const double count = fmax(1.0, ceil((2.0 * inverse_width * final_time) / cfl));
    if (!isfinite(count)) {
        return CK_PEC_NONFINITE;
    }
    if (count >= (double)SIZE_MAX || count >= 0x1p53) {
        return CK_PEC_INVALID;
    }
    size_t steps = (size_t)count;
    double dt = final_time / (double)steps;
    double scale = dt * inverse_width;
    if (2.0 * scale > cfl) {
        ++steps;
        dt = final_time / (double)steps;
        scale = dt * inverse_width;
    }
    if (dt <= 0.0 || scale <= 0.0 || 2.0 * scale > cfl) {
        return CK_PEC_INVALID;
    }
    ck_pec_plan *plan = malloc(sizeof(*plan));
    if (plan == NULL) {
        return CK_PEC_ALLOC;
    }
    ck_pec_state *scratch = malloc((3 * cells + 2 * n) * sizeof(*scratch));
    if (scratch == NULL) {
        free(plan);
        return CK_PEC_ALLOC;
    }
    *plan = (ck_pec_plan){.info = {n, steps, dt, 2.0 * scale}, .cells = cells, .scale = scale,
                          .euler = euler, .scratch = scratch, .current = scratch,
                          .stage = scratch + cells, .next = scratch + 2 * cells,
                          .left = scratch + 3 * cells, .right = scratch + 3 * cells + n};
    *out = plan;
    return CK_PEC_OK;
}

ck_pec_status ck_pec_plan_create(size_t n, double final_time, double cfl, ck_pec_plan **out)
{
    return pec_create_with_euler(n, final_time, cfl, pec_native_euler, out);
}

ck_pec_info ck_pec_plan_info(const ck_pec_plan *plan)
{
    return plan == NULL ? (ck_pec_info){0} : plan->info;
}

static bool pec_finite(const ck_pec_state *field, size_t cells)
{
    for (size_t i = 0; i < cells; ++i) {
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            if (!isfinite(field[i].v[m])) {
                return false;
            }
        }
    }
    return true;
}

ck_pec_status ck_pec_solve_observed(ck_pec_plan *plan, const ck_pec_state *initial, ck_pec_state *out,
                                  ck_pec_observer observer, void *context)
{
    if (plan == NULL || initial == NULL || out == NULL) {
        return CK_PEC_INVALID;
    }
    const size_t cells = plan->cells;
    const size_t bytes = cells * sizeof(*initial);
    if (!pec_finite(initial, cells)) {
        return CK_PEC_NONFINITE;
    }
    ck_pec_state *current = plan->current;
    ck_pec_state *next = plan->next;
    memcpy(current, initial, bytes);
    if (observer != NULL) {
        observer(0, current, cells, context);
    }
    for (size_t step = 0; step < plan->info.steps; ++step) {
        plan->euler(plan, current, plan->stage);
        plan->euler(plan, plan->stage, next);
        for (size_t i = 0; i < cells; ++i) {
            for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
                next[i].v[m] = 0.5 * current[i].v[m] + 0.5 * next[i].v[m];
            }
        }
        ck_pec_state *swap = current;
        current = next;
        next = swap;
        if (observer != NULL) {
            observer(step + 1, current, cells, context);
        }
    }
    if (!pec_finite(current, cells)) {
        return CK_PEC_NONFINITE;
    }
    memcpy(out, current, bytes);
    return CK_PEC_OK;
}

ck_pec_status ck_pec_solve(ck_pec_plan *plan, const ck_pec_state *initial, ck_pec_state *out)
{
    return ck_pec_solve_observed(plan, initial, out, NULL, NULL);
}

void ck_pec_plan_destroy(ck_pec_plan *plan)
{
    if (plan != NULL) {
        free(plan->scratch);
        free(plan);
    }
}
