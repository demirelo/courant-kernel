#include "mx2_internal.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   FLT_EVAL_METHOD == 0,
               "CK Maxwell requires binary64 operations");

static inline double mx2_minmod(double a, double b)
{
    return fmax(0.0, fmin(a, b)) + fmin(0.0, fmax(a, b));
}

static inline ck_mx2_state mx2_flux(enum mx2_axis axis, ck_mx2_state q)
{
    if (axis == MX2_X) {
        return (ck_mx2_state){{0.0, q.v[CK_MX2_BZ], -q.v[CK_MX2_BY],
                               0.0, -q.v[CK_MX2_EZ], q.v[CK_MX2_EY]}};
    }
    return (ck_mx2_state){{-q.v[CK_MX2_BZ], 0.0, q.v[CK_MX2_BX],
                           q.v[CK_MX2_EZ], 0.0, -q.v[CK_MX2_EX]}};
}

static inline void mx2_reconstruct(enum mx2_axis axis, ck_mx2_state before, ck_mx2_state center,
                                   ck_mx2_state after, ck_mx2_state *left, ck_mx2_state *right)
{
    const ck_mx2_state zm = mx2_characteristics(axis, before);
    const ck_mx2_state z = mx2_characteristics(axis, center);
    const ck_mx2_state zp = mx2_characteristics(axis, after);
    ck_mx2_state lo, hi;
    for (size_t m = 0; m < CK_MX2_COMPONENTS; ++m) {
        const double half_slope = 0.5 * mx2_minmod(z.v[m] - zm.v[m], zp.v[m] - z.v[m]);
        lo.v[m] = z.v[m] - half_slope;
        hi.v[m] = z.v[m] + half_slope;
    }
    *left = mx2_transverse(axis, lo);
    *right = mx2_transverse(axis, hi);
}

static inline void mx2_waves(enum mx2_axis axis, ck_mx2_state left, ck_mx2_state right,
                             ck_mx2_state *minus, ck_mx2_state *plus)
{
    ck_mx2_state jump;
    for (size_t m = 0; m < CK_MX2_COMPONENTS; ++m) {
        jump.v[m] = right.v[m] - left.v[m];
    }
    const ck_mx2_state flux_jump = mx2_flux(axis, jump);
    /* Reconstruction sets the zero-speed components to zero. This applies
     * A- and A+ on the transverse subspace without diffusing the nullspace. */
    for (size_t m = 0; m < CK_MX2_COMPONENTS; ++m) {
        minus->v[m] = -0.5 * (jump.v[m] - flux_jump.v[m]);
        plus->v[m] = 0.5 * (jump.v[m] + flux_jump.v[m]);
    }
}

static inline ck_mx2_state mx2_volume(enum mx2_axis axis, ck_mx2_state left, ck_mx2_state right)
{
    const ck_mx2_state fl = mx2_flux(axis, left);
    ck_mx2_state fr = mx2_flux(axis, right);
    for (size_t m = 0; m < CK_MX2_COMPONENTS; ++m) {
        fr.v[m] -= fl.v[m];
    }
    return fr;
}

#define MX2_EULER mx2_native_euler
#define MX2_RECONSTRUCT mx2_reconstruct
#define MX2_WAVES mx2_waves
#define MX2_VOLUME mx2_volume
#include "mx2_spatial.h"

ck_mx2_status mx2_create_with_euler(size_t n, double final_time, double cfl, mx2_euler euler,
                                   ck_mx2_plan **out)
{
    if (out == NULL) {
        return CK_MX2_INVALID;
    }
    *out = NULL;
    if (n < 3 || euler == NULL || n > SIZE_MAX / n) {
        return CK_MX2_INVALID;
    }
    if (!isfinite(final_time) || !isfinite(cfl)) {
        return CK_MX2_NONFINITE;
    }
    if (final_time <= 0.0 || cfl <= 0.0 || cfl > 0.4) {
        return CK_MX2_INVALID;
    }
    const size_t cells = n * n;
    if (cells > SIZE_MAX / (7 * sizeof(ck_mx2_state))) {
        return CK_MX2_INVALID;
    }
    const double inverse_width = (double)n;
    const double steps_real = fmax(1.0, ceil((2.0 * inverse_width * final_time) / cfl));
    if (!isfinite(steps_real)) {
        return CK_MX2_NONFINITE;
    }
    if (steps_real >= (double)SIZE_MAX || steps_real >= 0x1p53) {
        return CK_MX2_INVALID;
    }
    size_t steps = (size_t)steps_real;
    double dt = final_time / (double)steps;
    double scale = dt * inverse_width;
    if (2.0 * scale > cfl) {
        ++steps;
        dt = final_time / (double)steps;
        scale = dt * inverse_width;
    }
    if (dt <= 0.0 || scale <= 0.0 || 2.0 * scale > cfl) {
        return CK_MX2_INVALID;
    }

    ck_mx2_plan *plan = malloc(sizeof(*plan));
    if (plan == NULL) {
        return CK_MX2_ALLOC;
    }
    ck_mx2_state *scratch = malloc(7 * cells * sizeof(*scratch));
    if (scratch == NULL) {
        free(plan);
        return CK_MX2_ALLOC;
    }
    *plan = (ck_mx2_plan){
        .info = {n, steps, dt, 2.0 * scale},
        .cells = cells,
        .scale = scale,
        .euler = euler,
        .scratch = scratch,
        .left = scratch,
        .right = scratch + cells,
        .minus = scratch + 2 * cells,
        .plus = scratch + 3 * cells,
        .current = scratch + 4 * cells,
        .stage = scratch + 5 * cells,
        .next = scratch + 6 * cells
    };
    *out = plan;
    return CK_MX2_OK;
}

ck_mx2_status ck_mx2_plan_create(size_t n, double final_time, double cfl, ck_mx2_plan **out)
{
    return mx2_create_with_euler(n, final_time, cfl, mx2_native_euler, out);
}

ck_mx2_info ck_mx2_plan_info(const ck_mx2_plan *plan)
{
    return plan == NULL ? (ck_mx2_info){0} : plan->info;
}

static bool mx2_finite(const ck_mx2_state *q, size_t cells)
{
    for (size_t i = 0; i < cells; ++i) {
        for (size_t m = 0; m < CK_MX2_COMPONENTS; ++m) {
            if (!isfinite(q[i].v[m])) {
                return false;
            }
        }
    }
    return true;
}

ck_mx2_status ck_mx2_solve_observed(ck_mx2_plan *plan, const ck_mx2_state *initial, ck_mx2_state *out,
                                  ck_mx2_observer observer, void *context)
{
    if (plan == NULL || initial == NULL || out == NULL) {
        return CK_MX2_INVALID;
    }
    const size_t cells = plan->cells;
    const size_t bytes = cells * sizeof(*initial);
    if (!mx2_finite(initial, cells)) {
        return CK_MX2_NONFINITE;
    }
    ck_mx2_state *current = plan->current;
    ck_mx2_state *next = plan->next;
    memcpy(current, initial, bytes);
    if (observer != NULL) {
        observer(0, current, cells, context);
    }
    for (size_t step = 0; step < plan->info.steps; ++step) {
        plan->euler(plan, current, plan->stage);
        plan->euler(plan, plan->stage, next);
        for (size_t i = 0; i < cells; ++i) {
            for (size_t m = 0; m < CK_MX2_COMPONENTS; ++m) {
                next[i].v[m] = 0.5 * current[i].v[m] + 0.5 * next[i].v[m];
            }
        }
        ck_mx2_state *swap = current;
        current = next;
        next = swap;
        if (observer != NULL) {
            observer(step + 1, current, cells, context);
        }
    }
    if (!mx2_finite(current, cells)) {
        return CK_MX2_NONFINITE;
    }
    memcpy(out, current, bytes);
    return CK_MX2_OK;
}

ck_mx2_status ck_mx2_solve(ck_mx2_plan *plan, const ck_mx2_state *initial, ck_mx2_state *out)
{
    return ck_mx2_solve_observed(plan, initial, out, NULL, NULL);
}

void ck_mx2_plan_destroy(ck_mx2_plan *plan)
{
    if (plan != NULL) {
        free(plan->scratch);
        free(plan);
    }
}
