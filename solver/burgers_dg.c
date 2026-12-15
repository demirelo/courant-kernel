#include "burgers_dg_internal.h"

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static const double cfl_limit = 0.1;
enum { step_limit = 100000, retry_limit = 12 };

static double trace(int degree, ck_burgers_dg_cell q, int side)
{
    const double linear = q.mode[0] + side * q.mode[1];
    return degree == 2 ? linear + q.mode[2] : linear;
}

static double flux(double left, double right)
{
    const double speed = fmax(fabs(left), fabs(right));
    return 0.5 * (0.5 * (left * left + right * right) - speed * (right - left));
}

static ck_burgers_dg_cell volume(int degree, ck_burgers_dg_cell q)
{
    static const double nodes[2][3] = {{-0.57735026918962576, 0.57735026918962576, 0},
                                       {-0.77459666924148338, 0, 0.77459666924148338}};
    static const double weights[2][3] = {{1, 1, 0}, {5.0 / 9, 8.0 / 9, 5.0 / 9}};
    ck_burgers_dg_cell result = {{0}};
    for (int j = 0; j <= degree; ++j) {
        const double x = nodes[degree - 1][j];
        double u = q.mode[0] + q.mode[1] * x;
        if (degree == 2) {
            u += q.mode[2] * 0.5 * (3 * x * x - 1);
        }
        const double contribution = weights[degree - 1][j] * (0.5 * u * u);
        result.mode[1] += contribution;
        result.mode[2] += (3 * x) * contribution;
    }
    if (degree == 1) {
        result.mode[2] = 0;
    }
    return result;
}

const burgers_dg_components burgers_dg_native = {trace, flux, volume};

double burgers_dg_residual(ck_burgers_dg_config config, const burgers_dg_components *ops,
                           const ck_burgers_dg_cell *restrict q, ck_burgers_dg_cell *restrict rhs)
{
    const size_t n = config.cells;
    const int degree = config.degree;
    const double right_edge = ops->trace(degree, q[n - 1], 1);
    const double left_boundary = ops->flux(config.periodic ? right_edge : 0,
                                           ops->trace(degree, q[0], -1));
    const double right_boundary = config.periodic ? left_boundary : ops->flux(right_edge, right_edge);
    double left = left_boundary;
    for (size_t j = 0; j < n; ++j) {
        const double right = j + 1 == n ? right_boundary : ops->flux(
            ops->trace(degree, q[j], 1), ops->trace(degree, q[j + 1], -1));
        const ck_burgers_dg_cell integral = ops->volume(degree, q[j]);
        rhs[j] = (ck_burgers_dg_cell){{(double)n * (left - right),
            (3.0 * (double)n) * ((integral.mode[1] - right) - left),
            degree == 2 ? (5.0 * (double)n) * ((integral.mode[2] - right) + left) : 0}};
        left = right;
    }
    return right_boundary - left_boundary;
}

static double minmod(double a, double b, double c)
{
    return fmax(0, fmin(a, fmin(b, c))) + fmin(0, fmax(a, fmax(b, c)));
}

static void record_nodes(ck_burgers_dg_cell q, size_t *count, size_t *over_tol, double *maximum)
{
    const double a = q.mode[0], b = q.mode[1], c = q.mode[2];
    const double neighbors[3] = {(a - b) + c, a - 0.5 * c, (a + b) + c};
    for (size_t j = 0; j < 3; ++j) {
        const double gap = fmax(0, fmax(-neighbors[j], neighbors[j] - 1));
        *count += gap > 0;
        *over_tol += gap > 1e-10;
        *maximum = fmax(*maximum, gap);
    }
}

static void limit(size_t n, ck_burgers_dg_cell *q, ck_burgers_dg_stats *stats)
{
    for (size_t j = 0; j < n; ++j) {
        const double mean = q[j].mode[0];
        const double left_jump = mean - (j == 0 ? 0 : q[j - 1].mode[0]);
        const double right_jump = (j + 1 == n ? mean : q[j + 1].mode[0]) - mean;
        const double slope = q[j].mode[1], quadratic = q[j].mode[2];
        const double right_dev = slope + quadratic, left_dev = slope - quadratic;
        if (minmod(right_dev, left_jump, right_jump) != right_dev ||
            minmod(left_dev, left_jump, right_jump) != left_dev) {
            q[j].mode[1] = minmod(slope, left_jump, right_jump);
            q[j].mode[2] = 0;
            ++stats->slope_changes;
        }
        const double p1 = q[j].mode[1], p2 = q[j].mode[2];
        const double low = fmin(p2 - p1, fmin(-0.5 * p2, p2 + p1));
        const double high = fmax(p2 - p1, fmax(-0.5 * p2, p2 + p1));
        double factor = 1;
        const double mean_violation = fmax(-mean, mean - 1);
        if (mean_violation > 0) {
            ++stats->mean_violations;
            stats->maximum_mean_violation = fmax(stats->maximum_mean_violation, mean_violation);
        }
        if (low < 0 && mean + low < 0) {
            factor = fmin(factor, mean / -low);
        }
        if (high > 0 && mean + high > 1) {
            factor = fmin(factor, (1 - mean) / high);
        }
        factor = fmax(0, factor);
        if (factor < 1) {
            q[j].mode[1] *= factor;
            q[j].mode[2] *= factor;
            ++stats->scalings;
        }
        record_nodes(q[j], &stats->node_violations, &stats->node_violations_over_tol,
                     &stats->maximum_node_violation);
    }
}

static double maximum_speed(size_t n, int degree, const ck_burgers_dg_cell *q)
{
    double bound = 0;
    for (size_t j = 0; j < n; ++j) {
        const double a = q[j].mode[0], b = q[j].mode[1], c = degree == 2 ? q[j].mode[2] : 0;
        if (!isfinite(a) || !isfinite(b) || !isfinite(c)) {
            return INFINITY;
        }
        /* The quadratic's only possible interior extremum is -b/(3c). */
        const double left = (a - b) + c, right = (a + b) + c;
        bound = fmax(bound, fmax(fabs(left), fabs(right)));
        if (fabs(b) / 3 < fabs(c)) {
            const double x = (-b / 3) / c;
            bound = fmax(bound, fabs(a + x * b + 0.5 * (3 * x * x - 1) * c));
        }
    }
    return bound;
}

static double mass(size_t n, const ck_burgers_dg_cell *q)
{
    double sum = 0;
    for (size_t j = 0; j < n; ++j) {
        sum += q[j].mode[0];
    }
    return sum / (double)n;
}

static void update(size_t n, const ck_burgers_dg_cell *base, const ck_burgers_dg_cell *current,
                   double dt, double weight, ck_burgers_dg_cell *rhs)
{
    for (size_t j = 0; j < n; ++j) {
        for (size_t m = 0; m < 3; ++m) {
            const double next = current[j].mode[m] + dt * rhs[j].mode[m];
            rhs[j].mode[m] = base[j].mode[m] + weight * (next - base[j].mode[m]);
        }
    }
}

static ck_burgers_dg_status try_step(ck_burgers_dg_config config, const burgers_dg_components *ops,
                                    const ck_burgers_dg_cell *q, ck_burgers_dg_cell *a,
                                    ck_burgers_dg_cell *b, double dt, double speed,
                                    ck_burgers_dg_stats *trial, double *outflow)
{
    static const double weights[3] = {1, 0.25, 2.0 / 3};
    static const double flux_weights[3] = {1.0 / 6, 1.0 / 6, 2.0 / 3};
    const ck_burgers_dg_cell *stage = q;
    const size_t n = config.cells;
    trial->maximum_cfl = (dt * (double)n) * speed;
    *outflow = 0;
    for (int s = 0; s < 3; ++s) {
        trial->failure_stage = s + 1;
        ck_burgers_dg_cell *next = s == 1 ? b : a;
        const double outward = burgers_dg_residual(config, ops, stage, next);
        update(n, q, stage, dt, weights[s], next);
        double next_speed = maximum_speed(n, config.degree, next);
        if (!isfinite(outward) || !isfinite(next_speed)) {
            return CK_BURGERS_DG_NONFINITE;
        }
        if (config.limited) {
            limit(n, next, trial);
            next_speed = maximum_speed(n, config.degree, next);
            if (!isfinite(next_speed)) {
                return CK_BURGERS_DG_NONFINITE;
            }
        }
        const double cfl = (dt * (double)n) * next_speed;
        if (cfl > cfl_limit) {
            return CK_BURGERS_DG_RETRY_LIMIT;
        }
        trial->maximum_cfl = fmax(trial->maximum_cfl, cfl);
        *outflow += flux_weights[s] * outward;
        stage = next;
    }
    trial->failure_stage = 0;
    return CK_BURGERS_DG_OK;
}

ck_burgers_dg_status burgers_dg_solve_with(ck_burgers_dg_config config,
                                         const burgers_dg_components *components,
                                         const ck_burgers_dg_cell *initial,
                                         ck_burgers_dg_cell *out, ck_burgers_dg_stats *stats)
{
    if (stats == NULL) {
        return CK_BURGERS_DG_INVALID;
    }
    *stats = (ck_burgers_dg_stats){0};
    const size_t n = config.cells;
    if (initial == NULL || out == NULL || n < 2 || n > SIZE_MAX / sizeof(*initial) / 3 ||
        config.degree < 1 || config.degree > 2 || !isfinite(config.final_time) ||
        config.final_time <= 0 || (config.periodic && config.limited)) {
        return CK_BURGERS_DG_INVALID;
    }
    double speed = maximum_speed(n, config.degree, initial);
    if (!isfinite(speed)) {
        return CK_BURGERS_DG_NONFINITE;
    }
    ck_burgers_dg_cell *scratch = malloc(3 * n * sizeof(*scratch));
    if (scratch == NULL) {
        return CK_BURGERS_DG_ALLOC;
    }
    ck_burgers_dg_cell *current = scratch, *a = scratch + n, *b = scratch + 2 * n;
    memcpy(current, initial, n * sizeof(*current));
    if (config.degree == 1) {
        for (size_t j = 0; j < n; ++j) {
            current[j].mode[2] = 0;
        }
    }
    if (config.limited) {
        for (size_t j = 0; j < n; ++j) {
            record_nodes(current[j], &stats->initial_node_violations,
                         &stats->initial_node_violations_over_tol, &stats->initial_maximum_node_violation);
        }
    }
    stats->initial_mass = stats->final_mass = mass(n, current);
    ck_burgers_dg_status status = CK_BURGERS_DG_OK;
    while (stats->time < config.final_time && stats->steps < step_limit) {
        const double remaining = config.final_time - stats->time;
        double dt = speed == 0 ? remaining : fmin(remaining, (cfl_limit / (double)n) / speed);
        if (speed != 0 && (dt * (double)n) * speed > cfl_limit) {
            dt = nextafter(dt, 0);
        }
        ck_burgers_dg_stats trial;
        double outflow;
        for (unsigned retry = 0; ; ++retry) {
            trial = (ck_burgers_dg_stats){0};
            if (stats->time + dt == stats->time) {
                status = CK_BURGERS_DG_RETRY_LIMIT;
                break;
            }
            status = try_step(config, components, current, a, b, dt, speed, &trial, &outflow);
            if (status != CK_BURGERS_DG_RETRY_LIMIT || retry == retry_limit) {
                break;
            }
            dt *= 0.5;
            ++stats->retries;
        }
        if (status != CK_BURGERS_DG_OK) {
            stats->failure_stage = trial.failure_stage;
            break;
        }
        ck_burgers_dg_cell *previous = current;
        current = a;
        a = previous;
        stats->time = dt == remaining ? config.final_time : stats->time + dt;
        ++stats->steps;
        stats->integrated_outflow += dt * outflow;
        stats->final_mass = mass(n, current);
        const double imbalance = stats->final_mass - stats->initial_mass + stats->integrated_outflow;
        stats->maximum_mass_balance_error = fmax(stats->maximum_mass_balance_error, fabs(imbalance));
        stats->maximum_cfl = fmax(stats->maximum_cfl, trial.maximum_cfl);
        stats->maximum_dt_over_dx = fmax(stats->maximum_dt_over_dx, dt * (double)n);
        stats->slope_changes += trial.slope_changes;
        stats->scalings += trial.scalings;
        stats->mean_violations += trial.mean_violations;
        stats->maximum_mean_violation = fmax(stats->maximum_mean_violation, trial.maximum_mean_violation);
        stats->node_violations += trial.node_violations;
        stats->node_violations_over_tol += trial.node_violations_over_tol;
        stats->maximum_node_violation = fmax(stats->maximum_node_violation, trial.maximum_node_violation);
        speed = maximum_speed(n, config.degree, current);
    }
    if (status == CK_BURGERS_DG_OK && stats->time < config.final_time) {
        status = CK_BURGERS_DG_STEP_LIMIT;
    }
    memcpy(out, current, n * sizeof(*current));
    free(scratch);
    return status;
}

ck_burgers_dg_status ck_burgers_dg_solve(ck_burgers_dg_config config,
                                       const ck_burgers_dg_cell *initial,
                                       ck_burgers_dg_cell *out, ck_burgers_dg_stats *stats)
{
    return burgers_dg_solve_with(config, &burgers_dg_native, initial, out, stats);
}
