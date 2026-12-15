#include "cavity3.h"
#include "pec_internal.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   FLT_EVAL_METHOD == 0, "CK Cavity3 requires binary64 operations");

struct ck_cavity3_plan {
    ck_pec_info info;
    size_t cells;
    double scale;
    ck_pec_state *scratch;
};

static inline void face_states(ck_pec_state before, ck_pec_state left, ck_pec_state right,
                               ck_pec_state after, ck_pec_state *lo, ck_pec_state *hi)
{
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        const double jump = right.v[m] - left.v[m];
        lo->v[m] = left.v[m] + ((left.v[m] - before.v[m]) + 2.0 * jump) / 6.0;
        hi->v[m] = right.v[m] + ((right.v[m] - after.v[m]) - 2.0 * jump) / 6.0;
    }
}

static inline ck_pec_state face_flux(enum pec_axis axis, ck_pec_state before, ck_pec_state left,
                                    ck_pec_state right, ck_pec_state after)
{
    ck_pec_state lo, hi, sum;
    face_states(before, left, right, after, &lo, &hi);
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        sum.v[m] = lo.v[m] + hi.v[m];
    }
    ck_pec_state flux = pec_flux(axis, sum);
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        flux.v[m] = 0.5 * (flux.v[m] - (hi.v[m] - lo.v[m]));
    }
    return flux;
}

static inline void update_line(enum pec_axis axis, size_t n, size_t stride, double scale,
                               const ck_pec_state *restrict q, ck_pec_state *restrict out)
{
    ck_pec_state left = pec_reflect(axis, q[0]);
    ck_pec_state right = q[0];
    ck_pec_state after = q[stride];
    ck_pec_state incoming = face_flux(axis, pec_reflect(axis, after), left, right, after);
    const ck_pec_state ghost_near = pec_reflect(axis, q[(n - 1) * stride]);
    const ck_pec_state ghost_far = pec_reflect(axis, q[(n - 2) * stride]);

    for (size_t j = 0; j < n; ++j) {
        const size_t i = j * stride;
        const ck_pec_state before = left;
        left = right;
        right = after;
        after = j + 2 < n ? q[(j + 2) * stride] : (j + 2 == n ? ghost_near : ghost_far);
        const ck_pec_state outgoing = face_flux(axis, before, left, right, after);
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            const double value = axis == PEC_X ? q[i].v[m] : out[i].v[m];
            out[i].v[m] = value - scale * (outgoing.v[m] - incoming.v[m]);
        }
        incoming = outgoing;
    }
}

static void euler_step(size_t n, double scale, const ck_pec_state *restrict q,
                       ck_pec_state *restrict out)
{
    for (size_t line = 0; line < n; ++line) {
        update_line(PEC_X, n, 1, scale, q + line * n, out + line * n);
    }
    for (size_t line = 0; line < n; ++line) {
        update_line(PEC_Y, n, n, scale, q + line, out + line);
    }
}

static void blend(size_t cells, const ck_pec_state *base, double weight, ck_pec_state *forward)
{
    for (size_t i = 0; i < cells; ++i) {
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            const double initial = base[i].v[m];
            forward[i].v[m] = initial + weight * (forward[i].v[m] - initial);
        }
    }
}

ck_pec_status ck_cavity3_plan_create(size_t n, double final_time, double cfl, ck_cavity3_plan **out)
{
    if (out == NULL) {
        return CK_PEC_INVALID;
    }
    *out = NULL;
    if (n < 2 || n > (SIZE_MAX / sizeof(ck_pec_state) / 3) / n) {
        return CK_PEC_INVALID;
    }
    if (!isfinite(final_time) || !isfinite(cfl)) {
        return CK_PEC_NONFINITE;
    }
    if (final_time <= 0.0 || cfl <= 0.0 || cfl > 0.4) {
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
    const size_t cells = n * n;
    ck_cavity3_plan *plan = malloc(sizeof(*plan));
    if (plan == NULL) {
        return CK_PEC_ALLOC;
    }
    ck_pec_state *scratch = malloc(3 * cells * sizeof(*scratch));
    if (scratch == NULL) {
        free(plan);
        return CK_PEC_ALLOC;
    }
    *plan = (ck_cavity3_plan){.info = {n, steps, dt, 2.0 * scale}, .cells = cells,
                             .scale = scale, .scratch = scratch};
    *out = plan;
    return CK_PEC_OK;
}

ck_pec_info ck_cavity3_plan_info(const ck_cavity3_plan *plan)
{
    return plan == NULL ? (ck_pec_info){0} : plan->info;
}

void ck_cavity3_plan_destroy(ck_cavity3_plan *plan)
{
    if (plan != NULL) {
        free(plan->scratch);
        free(plan);
    }
}

static bool finite_field(const ck_pec_state *field, size_t cells)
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

ck_pec_status ck_cavity3_solve(ck_cavity3_plan *plan, const ck_pec_state *initial,
                              ck_pec_state *out, ck_pec_observer observer, void *context)
{
    if (plan == NULL || initial == NULL || out == NULL) {
        return CK_PEC_INVALID;
    }
    const size_t cells = plan->cells;
    const size_t bytes = cells * sizeof(*initial);
    if (!finite_field(initial, cells)) {
        return CK_PEC_NONFINITE;
    }
    ck_pec_state *current = plan->scratch;
    ck_pec_state *stage = current + cells;
    ck_pec_state *next = stage + cells;
    memcpy(current, initial, bytes);
    if (observer != NULL) {
        observer(0, current, cells, context);
    }
    for (size_t step = 0; step < plan->info.steps; ++step) {
        euler_step(plan->info.n, plan->scale, current, stage);
        euler_step(plan->info.n, plan->scale, stage, next);
        blend(cells, current, 0.25, next);
        euler_step(plan->info.n, plan->scale, next, stage);
        blend(cells, current, 2.0 / 3.0, stage);
        ck_pec_state *swap = current;
        current = stage;
        stage = swap;
        if (observer != NULL) {
            observer(step + 1, current, cells, context);
        }
    }
    if (!finite_field(current, cells)) {
        return CK_PEC_NONFINITE;
    }
    memcpy(out, current, bytes);
    return CK_PEC_OK;
}
