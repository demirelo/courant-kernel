#include "burgers2_internal.h"
#include "burgers2_quadrature.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   FLT_EVAL_METHOD == 0, "CK Burgers2 requires binary64 operations");

typedef struct { size_t cells, modes, values, scratch_values; } grid_shape;

static bool shape(ck_burgers2_config config, grid_shape *grid)
{
    if (config.nx == 0 || config.ny == 0 || config.degree < 1 || config.degree > 2) {
        return false;
    }
    const size_t width = (size_t)config.degree + 1;
    const size_t stride = 3 * width * width + 2 * width;
    if (config.nx > SIZE_MAX / sizeof(double) / stride / config.ny) {
        return false;
    }
    const size_t cells = config.nx * config.ny;
    *grid = (grid_shape){cells, width * width, cells * width * width, cells * stride};
    return true;
}

static bool valid_ops(const ck_burgers2_components *ops)
{
    return ops != NULL && ops->volume != NULL && ops->trace != NULL && ops->face_flux != NULL;
}

static inline void face_moments(const ck_burgers2_components *ops, int width, int axis,
                                const double *left, const double *right, double *out)
{
    for (int k = 0; k < width; ++k) {
        out[k] = 0;
    }
    for (size_t p = 0; p < 4; ++p) {
        const burgers2_node *node = burgers2_gauss4 + p;
        const double tangent = node->basis[1];
        const double a = ops->trace(left, axis, 1, tangent);
        const double b = ops->trace(right, axis, -1, tangent);
        const double flux_weight = ops->face_flux(axis, a, b) * node->weight;
        for (int k = 0; k < width; ++k) {
            out[k] += flux_weight * node->basis[k];
        }
    }
}

static void residual(ck_burgers2_config config, const ck_burgers2_components *ops,
                     const double *restrict q, double *restrict rhs,
                     double *restrict fx, double *restrict fy)
{
    const size_t nx = config.nx, ny = config.ny;
    const int width = config.degree + 1;
    const size_t modes = (size_t)(width * width), face = (size_t)width;
    const double x_measure = 2.0 * (double)nx, y_measure = 2.0 * (double)ny;
    const double parity[3] = {1, -1, 1};
    const double inv_norm[3] = {0.5, 1.5, 2.5};
    for (size_t y = 0; y < ny; ++y) {
        const size_t next_y = (y + 1 == ny ? 0 : y + 1) * nx;
        for (size_t x = 0; x < nx; ++x) {
            const size_t at = y * nx + x;
            const size_t next_x = y * nx + (x + 1 == nx ? 0 : x + 1);
            face_moments(ops, width, 0, q + at * modes, q + next_x * modes, fx + at * face);
            face_moments(ops, width, 1, q + at * modes, q + (next_y + x) * modes, fy + at * face);
        }
    }
    for (size_t y = 0; y < ny; ++y) {
        const size_t last_y = (y == 0 ? ny - 1 : y - 1) * nx;
        for (size_t x = 0; x < nx; ++x) {
            const size_t at = y * nx + x;
            const size_t last_x = y * nx + (x == 0 ? nx - 1 : x - 1);
            const double *east = fx + at * face, *west = fx + last_x * face;
            const double *north = fy + at * face, *south = fy + (last_y + x) * face;
            double vx[9], vy[9];
            ops->volume(q + at * modes, vx, vy);
            for (int j = 0; j < width; ++j) {
                for (int i = 0; i < width; ++i) {
                    const size_t k = (size_t)(i + width * j);
                    const double x_change = (vx[k] - east[j]) + parity[i] * west[j];
                    const double y_change = (vy[k] - north[i]) + parity[j] * south[i];
                    rhs[at * modes + k] = (inv_norm[i] * inv_norm[j]) *
                                          (x_measure * x_change + y_measure * y_change);
                }
            }
        }
    }
}

ck_burgers2_status ck_burgers2_rhs(ck_burgers2_config config, const ck_burgers2_components *ops,
                                   const double *q, double *rhs)
{
    grid_shape grid;
    if (!shape(config, &grid) || !valid_ops(ops) || q == NULL || rhs == NULL) {
        return CK_BURGERS2_INVALID;
    }
    const uintptr_t a = (uintptr_t)q, b = (uintptr_t)rhs;
    const uintptr_t distance = a < b ? b - a : a - b;
    if (distance < grid.values * sizeof(*q)) {
        return CK_BURGERS2_INVALID;
    }
    const size_t faces = grid.cells * ((size_t)config.degree + 1);
    double *work = malloc(2 * faces * sizeof(*work));
    if (work == NULL) {
        return CK_BURGERS2_ALLOC;
    }
    residual(config, ops, q, rhs, work, work + faces);
    free(work);
    for (size_t k = 0; k < grid.values; ++k) {
        if (!isfinite(rhs[k])) {
            return CK_BURGERS2_NONFINITE;
        }
    }
    return CK_BURGERS2_OK;
}

static ck_burgers2_status stage_metrics(grid_shape grid, const double *q, double *bound, double *mass)
{
    double max_bound = 0, sum_mean = 0;
    for (size_t cell = 0; cell < grid.cells; ++cell) {
        const double *mode = q + cell * grid.modes;
        double sum_abs = 0;
        for (size_t k = 0; k < grid.modes; ++k) {
            if (!isfinite(mode[k])) {
                return CK_BURGERS2_NONFINITE;
            }
            sum_abs += fabs(mode[k]);
        }
        max_bound = fmax(max_bound, sum_abs);
        sum_mean += mode[0];
    }
    *bound = max_bound;
    *mass = sum_mean / (double)grid.cells;
    return max_bound <= 1 ? CK_BURGERS2_OK : CK_BURGERS2_STAGE_BOUND;
}

static inline void update(size_t n, const double *base, const double *start, const double *rhs,
                          double dt, double weight, double *out)
{
    for (size_t k = 0; k < n; ++k) {
        const double previous = base[k];
        const double forward = start[k] + dt * rhs[k];
        out[k] = previous + weight * (forward - previous);
    }
}

static ck_burgers2_status integrate(ck_burgers2_config config, const ck_burgers2_components *ops,
                                    grid_shape grid, size_t steps, double initial_mass,
                                    double *current, double *stage, double *rhs, double *fx, double *fy,
                                    ck_burgers2_stats *stats)
{
    static const double weights[3] = {1, 0.25, 2.0 / 3};
    for (size_t step = 0; step < steps; ++step) {
        for (size_t substep = 0; substep < 3; ++substep) {
            const double *input = substep == 0 ? current : stage;
            double *output = substep < 2 ? stage : current;
            residual(config, ops, input, rhs, fx, fy);
            ++stats->rhs_evaluations;
            stats->x_face_nodes += 4 * grid.cells;
            stats->y_face_nodes += 4 * grid.cells;
            update(grid.values, current, input, rhs, stats->dt, weights[substep], output);
            double bound, mass;
            const ck_burgers2_status status = stage_metrics(grid, output, &bound, &mass);
            if (status != CK_BURGERS2_NONFINITE) {
                stats->max_stage_bound = fmax(stats->max_stage_bound, bound);
                stats->max_mass_drift = fmax(stats->max_mass_drift, fabs(mass - initial_mass));
            }
            if (status != CK_BURGERS2_OK) {
                return status;
            }
        }
        ++stats->steps;
        stats->time = stats->steps == steps ? config.final_time : (double)stats->steps * stats->dt;
    }
    return CK_BURGERS2_OK;
}

ck_burgers2_status ck_burgers2_solve_with(ck_burgers2_config config, const ck_burgers2_components *ops,
                                         const double *initial, double *out, ck_burgers2_stats *stats)
{
    if (stats == NULL) {
        return CK_BURGERS2_INVALID;
    }
    *stats = (ck_burgers2_stats){0};
    grid_shape grid;
    if (!shape(config, &grid) || !valid_ops(ops) || initial == NULL || out == NULL ||
        !isfinite(config.final_time) || config.final_time <= 0) {
        return CK_BURGERS2_INVALID;
    }
    const double inv_width_sum = (double)config.nx + (double)config.ny;
    const double planned = fmax(1, ceil((config.final_time / 0.08) * inv_width_sum));
    if (planned >= 0x1p53 || planned >= (double)(SIZE_MAX / grid.cells / 12)) {
        return CK_BURGERS2_INVALID;
    }
    const size_t steps = (size_t)planned;
    stats->dt = config.final_time / (double)steps;
    double initial_mass;
    ck_burgers2_status status = stage_metrics(grid, initial, &stats->max_stage_bound, &initial_mass);
    if (status != CK_BURGERS2_OK) {
        return status;
    }
    double *current = malloc(grid.scratch_values * sizeof(*current));
    if (current == NULL) {
        return CK_BURGERS2_ALLOC;
    }
    double *stage = current + grid.values, *rhs = stage + grid.values;
    double *fx = rhs + grid.values, *fy = fx + grid.cells * ((size_t)config.degree + 1);
    const size_t bytes = grid.values * sizeof(*current);
    memcpy(current, initial, bytes);
    status = integrate(config, ops, grid, steps, initial_mass, current, stage, rhs, fx, fy, stats);
    if (status == CK_BURGERS2_OK) {
        memcpy(out, current, bytes);
    }
    free(current);
    return status;
}

ck_burgers2_status ck_burgers2_solve(ck_burgers2_config config, const double *initial,
                                    double *out, ck_burgers2_stats *stats)
{
    const ck_burgers2_components *ops = config.degree == 1 ? &ck_burgers2_ops_generated_p1 :
                                                           &ck_burgers2_ops_generated_p2;
    return ck_burgers2_solve_with(config, ops, initial, out, stats);
}
