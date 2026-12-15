#include "dg2_internal.h"

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

static inline double trace(const double *state, bool axis_y, bool positive, double tangent)
{
    const size_t normal_stride = axis_y ? 3 : 1;
    const size_t tangent_stride = axis_y ? 1 : 3;
    const double face = positive ? 1.0 : -1.0;
    double modes[3];
    for (size_t k = 0; k < 3; ++k) {
        const double *line = state + k * tangent_stride;
        modes[k] = line[0] + face * line[normal_stride] + line[2 * normal_stride];
    }
    return modes[0] + tangent * modes[1] + (0.5 * (3.0 * tangent * tangent - 1.0)) * modes[2];
}

static inline double physical_flux(bool axis_y, double speed, double value)
{
    (void)axis_y;
    return speed * value;
}

#include "dg2_volume.h"
#include "dg2_spatial.inc"

size_t ck_dg2_workspace_values(size_t side)
{
    const size_t values_per_cell = 4 * CK_DG2_MODES + 2 * CK_DG2_FACE_MODES;
    if (side < 2 || side % 2 != 0 || side > SIZE_MAX / sizeof(double) / values_per_cell / side) {
        return 0;
    }
    return side * side * values_per_cell;
}

ck_dg2_status ck_dg2_integrate(const ck_dg2_config *config, const double *initial, double *output,
                               double *workspace, size_t workspace_values, ck_dg2_rhs rhs)
{
    if (!config || !initial || !output) {
        return CK_DG2_INVALID;
    }
    const size_t side = config->side;
    const size_t required = ck_dg2_workspace_values(side);
    const double dt = config->dt;
    if (required == 0 || !isfinite(dt) || dt < 0 || dt * (double)side > 0.125) {
        return CK_DG2_INVALID;
    }
    const size_t count = side * side * CK_DG2_MODES;
    for (size_t k = 0; k < count; ++k) {
        if (!isfinite(initial[k])) {
            return CK_DG2_NONFINITE;
        }
    }
    if (dt == 0.0 || config->steps == 0) {
        memmove(output, initial, count * sizeof(*output));
        return CK_DG2_OK;
    }
    if (!workspace || workspace_values < required) {
        return CK_DG2_INVALID;
    }
    double *state = workspace;
    double *stage1 = workspace + count;
    double *stage2 = workspace + 2 * count;
    double *slope = workspace + 3 * count;
    double *flux_x = workspace + 4 * count;
    double *flux_y = flux_x + side * side * CK_DG2_FACE_MODES;
    memcpy(state, initial, count * sizeof(*state));
    for (size_t step = 0; step < config->steps; ++step) {
        rhs(side, state, slope, flux_x, flux_y);
        for (size_t k = 0; k < count; ++k) {
            stage1[k] = state[k] + dt * slope[k];
        }
        rhs(side, stage1, slope, flux_x, flux_y);
        for (size_t k = 0; k < count; ++k) {
            stage2[k] = 0.75 * state[k] + 0.25 * (stage1[k] + dt * slope[k]);
        }
        rhs(side, stage2, slope, flux_x, flux_y);
        for (size_t k = 0; k < count; ++k) {
            state[k] = (1.0 / 3.0) * state[k] + (2.0 / 3.0) * (stage2[k] + dt * slope[k]);
        }
    }
    for (size_t k = 0; k < count; ++k) {
        if (!isfinite(state[k])) {
            return CK_DG2_NONFINITE;
        }
    }
    memcpy(output, state, count * sizeof(*output));
    return CK_DG2_OK;
}

ck_dg2_status ck_dg2_solve(const ck_dg2_config *config, const double *initial, double *output,
                           double *workspace, size_t workspace_values)
{
    return ck_dg2_integrate(config, initial, output, workspace, workspace_values, apply_rhs);
}
