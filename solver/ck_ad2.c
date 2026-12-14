#include "ck_ad2.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   DBL_MIN_EXP == -1021 && sizeof(double) == 8,
               "CK AD2 requires binary64 double");
_Static_assert(FLT_EVAL_METHOD == 0, "CK AD2 requires binary64 intermediate results");

struct cell_weights {
    double center;
    double east;
    double west;
    double north;
    double south;
};

struct ck_ad2_plan {
    ck_ad2_info info;
    size_t n;
    size_t batch;
    size_t row_values;
    size_t field_values;
    struct cell_weights *weights;
    double *first;
    double *second;
};

static bool checked_product(size_t a, size_t b, size_t *out)
{
    if (a != 0 && b > SIZE_MAX / a) {
        return false;
    }
    *out = a * b;
    return true;
}

static bool all_finite(const double *values, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        if (!isfinite(values[i])) {
            return false;
        }
    }
    return true;
}

/* Private injection point for comparing coefficient formulas under the
 * same allocation, validation and execution code. The public API always
 * selects centered_weights. */
typedef struct cell_weights (*weight_builder)(double, double, double, double,
                                               double, double, double, double);

static struct cell_weights centered_weights(double D, double inverse_width, double dt,
                                             double mu, double east, double west,
                                             double north, double south)
{
    (void)D;
    const double c_east = (0.5 * east) * inverse_width * dt;
    const double c_west = (0.5 * west) * inverse_width * dt;
    const double c_north = (0.5 * north) * inverse_width * dt;
    const double c_south = (0.5 * south) * inverse_width * dt;
    struct cell_weights w = {
        .center = (1.0 - 4.0 * mu) - ((c_east - c_west) + (c_north - c_south)),
        .east = mu - c_east,
        .west = mu + c_west,
        .north = mu - c_north,
        .south = mu + c_south
    };
    return w;
}

static ck_ad2_status prepare_weights(ck_ad2_plan *plan, const ck_ad2_config *config,
                                     double mu, weight_builder build)
{
    const size_t n = plan->n;
    const double inverse_width = (double)n;
    const double dt = plan->info.dt;
    const double divergence_scale = 64.0 * DBL_EPSILON * inverse_width;
    for (size_t y = 0; y < n; ++y) {
        const size_t south_y = y == 0 ? n - 1 : y - 1;
        for (size_t x = 0; x < n; ++x) {
            const size_t cell = y * n + x;
            const size_t west_x = x == 0 ? n - 1 : x - 1;
            const double east = config->east[cell];
            const double west = config->east[y * n + west_x];
            const double north = config->north[cell];
            const double south = config->north[south_y * n + x];
            const double divergence = inverse_width * ((east - west) + (north - south));
            const double face_speed = fmax(fmax(fabs(east), fabs(west)),
                                           fmax(fabs(north), fabs(south)));
            const double rounding_limit = divergence_scale * face_speed;
            if (!isfinite(divergence) || !isfinite(rounding_limit)) {
                return CK_AD2_NONFINITE;
            }
            const double abs_divergence = fabs(divergence);
            if (abs_divergence > fmin(config->divergence_tol, rounding_limit)) {
                return CK_AD2_DIVERGENCE;
            }
            if (abs_divergence > plan->info.max_abs_divergence) {
                plan->info.max_abs_divergence = abs_divergence;
            }

            struct cell_weights w = build(config->diffusivity, inverse_width, dt, mu,
                                          east, west, north, south);
            if (!isfinite(w.center) || !isfinite(w.east) || !isfinite(w.west) ||
                !isfinite(w.north) || !isfinite(w.south)) {
                return CK_AD2_NONFINITE;
            }
            if (w.east < 0.0 || w.west < 0.0 || w.north < 0.0 || w.south < 0.0) {
                return CK_AD2_PE;
            }
            if (w.center < 0.0) {
                return CK_AD2_INVALID;
            }
            plan->weights[cell] = w;
        }
    }
    return CK_AD2_OK;
}

static ck_ad2_status create_plan(const ck_ad2_config *config, ck_ad2_plan **out,
                                 weight_builder build)
{
    if (out == NULL) {
        return CK_AD2_INVALID;
    }
    *out = NULL;
    if (config == NULL || config->n < 3 || config->batch == 0 ||
        config->east == NULL || config->north == NULL) {
        return CK_AD2_INVALID;
    }
    if (!isfinite(config->diffusivity) || !isfinite(config->final_time) ||
        !isfinite(config->divergence_tol)) {
        return CK_AD2_NONFINITE;
    }
    if (config->diffusivity <= 0.0 || config->final_time <= 0.0 ||
        config->divergence_tol < 0.0) {
        return CK_AD2_INVALID;
    }

    const size_t n = config->n;
    size_t cells, row_values, field_values, field_bytes, weight_bytes;
    if (!checked_product(n, n, &cells) ||
        !checked_product(n, config->batch, &row_values) ||
        !checked_product(cells, config->batch, &field_values) ||
        !checked_product(field_values, sizeof(double), &field_bytes) ||
        !checked_product(cells, sizeof(struct cell_weights), &weight_bytes)) {
        return CK_AD2_INVALID;
    }

    const double inverse_width = (double)n;
    const double diffusion_per_width = config->diffusivity * inverse_width;
    const double speed_limit = 2.0 * diffusion_per_width;
    const double diffusion_rate = diffusion_per_width * inverse_width;
    const double step_ratio = 4.0 * config->diffusivity * config->final_time *
                              inverse_width * inverse_width / 0.9;
    if (!isfinite(diffusion_rate) || !isfinite(speed_limit) || !isfinite(step_ratio)) {
        return CK_AD2_NONFINITE;
    }
    const double steps = fmax(1.0, ceil(step_ratio));
    if (steps >= (double)SIZE_MAX) {
        return CK_AD2_INVALID;
    }
    const double dt = config->final_time / steps;
    if (!isfinite(dt) || dt <= 0.0) {
        return CK_AD2_INVALID;
    }
    const double mu = diffusion_rate * dt;
    if (!isfinite(mu)) {
        return CK_AD2_NONFINITE;
    }
    if (mu == 0.0) {
        return CK_AD2_INVALID;
    }

    double max_speed = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        const double east = config->east[i];
        const double north = config->north[i];
        if (!isfinite(east) || !isfinite(north)) {
            return CK_AD2_NONFINITE;
        }
        max_speed = fmax(max_speed, fmax(fabs(east), fabs(north)));
    }
    if (max_speed > speed_limit) {
        return CK_AD2_PE;
    }
    ck_ad2_plan *plan = calloc(1, sizeof(*plan));
    if (plan == NULL) {
        return CK_AD2_ALLOC;
    }
    plan->info.steps = (size_t)steps;
    plan->info.dt = dt;
    plan->info.max_peclet = max_speed / diffusion_per_width;
    plan->n = n;
    plan->batch = config->batch;
    plan->row_values = row_values;
    plan->field_values = field_values;
    plan->weights = malloc(weight_bytes);
    if (plan->weights == NULL) {
        ck_ad2_plan_destroy(plan);
        return CK_AD2_ALLOC;
    }
    const ck_ad2_status status = prepare_weights(plan, config, mu, build);
    if (status != CK_AD2_OK) {
        ck_ad2_plan_destroy(plan);
        return status;
    }

    plan->first = malloc(field_bytes);
    plan->second = malloc(field_bytes);
    if (plan->first == NULL || plan->second == NULL) {
        ck_ad2_plan_destroy(plan);
        return CK_AD2_ALLOC;
    }
    *out = plan;
    return CK_AD2_OK;
}

ck_ad2_status ck_ad2_plan_create(const ck_ad2_config *config, ck_ad2_plan **out)
{
    return create_plan(config, out, centered_weights);
}

ck_ad2_info ck_ad2_plan_info(const ck_ad2_plan *plan)
{
    return plan == NULL ? (ck_ad2_info){0} : plan->info;
}

static void step(const ck_ad2_plan *plan, const double *restrict input, double *restrict output)
{
    const size_t n = plan->n;
    const size_t batch = plan->batch;
    for (size_t y = 0; y < n; ++y) {
        const size_t north_y = y + 1 == n ? 0 : y + 1;
        const size_t south_y = y == 0 ? n - 1 : y - 1;
        const double *row = input + y * plan->row_values;
        const double *north_row = input + north_y * plan->row_values;
        const double *south_row = input + south_y * plan->row_values;
        double *out_row = output + y * plan->row_values;
        const struct cell_weights *weights = plan->weights + y * n;
        for (size_t x = 0; x < n; ++x) {
            const size_t east_x = x + 1 == n ? 0 : x + 1;
            const size_t west_x = x == 0 ? n - 1 : x - 1;
            const size_t offset = x * batch;
            const double *center = row + offset;
            const double *east = row + east_x * batch;
            const double *west = row + west_x * batch;
            const double *north = north_row + offset;
            const double *south = south_row + offset;
            double *next = out_row + offset;
            const struct cell_weights w = weights[x];
            for (size_t tracer = 0; tracer < batch; ++tracer) {
                double value = w.center * center[tracer];
                value += w.east * east[tracer];
                value += w.west * west[tracer];
                value += w.north * north[tracer];
                value += w.south * south[tracer];
                next[tracer] = value;
            }
        }
    }
}

ck_ad2_status ck_ad2_solve(ck_ad2_plan *plan, const double *initial, double *out)
{
    if (plan == NULL || initial == NULL || out == NULL) {
        return CK_AD2_INVALID;
    }
    if (!all_finite(initial, plan->field_values)) {
        return CK_AD2_NONFINITE;
    }

    const double *current = initial;
    double *next = plan->first;
    for (size_t i = 0; i < plan->info.steps; ++i) {
        step(plan, current, next);
        current = next;
        next = next == plan->first ? plan->second : plan->first;
    }
    if (!all_finite(current, plan->field_values)) {
        return CK_AD2_NONFINITE;
    }
    memcpy(out, current, plan->field_values * sizeof(double));
    return CK_AD2_OK;
}

void ck_ad2_plan_destroy(ck_ad2_plan *plan)
{
    if (plan != NULL) {
        free(plan->second);
        free(plan->first);
        free(plan->weights);
        free(plan);
    }
}
