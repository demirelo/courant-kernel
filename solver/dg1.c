#include "dg1_internal.h"

#include <math.h>
#include <stdint.h>
#include <string.h>

static void rhs_p1_positive(const ck_dg1_config *config, const double *state, double *rhs)
{
    const double scale = config->speed / config->cell_width;
    const double scale1 = 3.0 * scale;
    const size_t end = 2 * config->cells;
    double incoming = state[end - 2] + state[end - 1];
    for (size_t k = 0; k < end; k += 2) {
        const double outgoing = state[k] + state[k + 1];
        rhs[k] = scale * (incoming - outgoing);
        rhs[k + 1] = scale1 * (2.0 * state[k] - incoming - outgoing);
        incoming = outgoing;
    }
}

static void rhs_p2_positive(const ck_dg1_config *config, const double *state, double *rhs)
{
    const double scale = config->speed / config->cell_width;
    const double scale1 = 3.0 * scale;
    const double scale2 = 5.0 * scale;
    const size_t end = 3 * config->cells;
    double incoming = state[end - 3] + state[end - 2] + state[end - 1];
    for (size_t k = 0; k < end; k += 3) {
        const double outgoing = state[k] + state[k + 1] + state[k + 2];
        const double jump = incoming - outgoing;
        rhs[k] = scale * jump;
        rhs[k + 1] = scale1 * (2.0 * state[k] - incoming - outgoing);
        rhs[k + 2] = scale2 * (2.0 * state[k + 1] + jump);
        incoming = outgoing;
    }
}

static void rhs_p1_negative(const ck_dg1_config *config, const double *state, double *rhs)
{
    const double scale = -config->speed / config->cell_width;
    const double scale1 = 3.0 * scale;
    double incoming = state[0] - state[1];
    for (size_t end = 2 * config->cells; end != 0; end -= 2) {
        const size_t k = end - 2;
        const double outgoing = state[k] - state[k + 1];
        rhs[k] = scale * (incoming - outgoing);
        rhs[k + 1] = scale1 * (incoming + outgoing - 2.0 * state[k]);
        incoming = outgoing;
    }
}

static void rhs_p2_negative(const ck_dg1_config *config, const double *state, double *rhs)
{
    const double scale = -config->speed / config->cell_width;
    const double scale1 = 3.0 * scale;
    const double scale2 = 5.0 * scale;
    double incoming = state[0] - state[1] + state[2];
    for (size_t end = 3 * config->cells; end != 0; end -= 3) {
        const size_t k = end - 3;
        const double outgoing = state[k] - state[k + 1] + state[k + 2];
        const double jump = incoming - outgoing;
        rhs[k] = scale * jump;
        rhs[k + 1] = scale1 * (incoming + outgoing - 2.0 * state[k]);
        rhs[k + 2] = scale2 * (jump - 2.0 * state[k + 1]);
        incoming = outgoing;
    }
}

size_t ck_dg1_workspace_values(size_t cells, unsigned degree)
{
    if (degree < 1 || degree > 2 || cells < 2 ||
        cells > SIZE_MAX / (4 * (degree + 1) * sizeof(double))) {
        return 0;
    }
    return 4 * cells * (degree + 1);
}

ck_dg1_status ck_dg1_integrate(const ck_dg1_config *config, const double *initial,
                               double *output, double *workspace, size_t workspace_values,
                               ck_dg1_rhs rhs)
{
    if (!config || !initial || !output) {
        return CK_DG1_INVALID;
    }
    const size_t required = ck_dg1_workspace_values(config->cells, config->degree);
    const double width = config->cell_width;
    const double dt = config->dt;
    if (required == 0 || !isfinite(width) || width <= 0.0 || !isfinite(config->speed) ||
        !isfinite(dt) || dt < 0.0) {
        return CK_DG1_INVALID;
    }

    const size_t count = required / 4;
    for (size_t k = 0; k < count; ++k) {
        if (!isfinite(initial[k])) {
            return CK_DG1_NONFINITE;
        }
    }
    if (config->speed == 0.0 || dt == 0.0 || config->steps == 0) {
        memmove(output, initial, count * sizeof(*output));
        return CK_DG1_OK;
    }
    const double scale = fabs(config->speed) / width;
    if (!isfinite(5.0 * scale) || scale * dt > 0.125 ||
        !workspace || workspace_values < required) {
        return CK_DG1_INVALID;
    }

    double *state = workspace;
    double *stage1 = workspace + count;
    double *stage2 = workspace + 2 * count;
    double *slope = workspace + 3 * count;
    memcpy(state, initial, count * sizeof(*state));
    for (size_t step = 0; step < config->steps; ++step) {
        rhs(config, state, slope);
        for (size_t k = 0; k < count; ++k) {
            stage1[k] = state[k] + dt * slope[k];
        }
        rhs(config, stage1, slope);
        for (size_t k = 0; k < count; ++k) {
            stage2[k] = 0.75 * state[k] + 0.25 * (stage1[k] + dt * slope[k]);
        }
        rhs(config, stage2, slope);
        for (size_t k = 0; k < count; ++k) {
            state[k] = (1.0 / 3.0) * state[k] + (2.0 / 3.0) * (stage2[k] + dt * slope[k]);
        }
    }
    for (size_t k = 0; k < count; ++k) {
        if (!isfinite(state[k])) {
            return CK_DG1_NONFINITE;
        }
    }
    memcpy(output, state, count * sizeof(*output));
    return CK_DG1_OK;
}

ck_dg1_status ck_dg1_solve(const ck_dg1_config *config, const double *initial,
                           double *output, double *workspace, size_t workspace_values)
{
    if (!config) {
        return CK_DG1_INVALID;
    }
    /* The Legendre mass inverse is diagonal. Analytic volume terms are
       0, 2*a*f_0 and 2*a*f_1. Reflection flips the odd mode. */
    ck_dg1_rhs rhs = config->speed < 0.0 ? rhs_p1_negative : rhs_p1_positive;
    if (config->degree == 2) {
        rhs = config->speed < 0.0 ? rhs_p2_negative : rhs_p2_positive;
    }
    return ck_dg1_integrate(config, initial, output, workspace, workspace_values, rhs);
}
