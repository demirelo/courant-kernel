#include "ck_cheb.h"

#ifndef CK_CHEB_AD2_INCLUDED
#include "ck_ad2.c"
#endif

enum { CHEB_MAX_DEGREE = 64, CHEB_MAX_STEPS = 512, CHEB_FIELDS = 5 };

struct ck_cheb_plan {
    ck_ad2_plan *ad2;
    ck_cheb_options options;
    ck_cheb_info info;
    size_t cells;
    bool eligible;
    double rho_power;
    double coefficients[CHEB_MAX_DEGREE + 1];
    double *scratch;
    ck_cheb_tracer_info *tracers;
};

static ck_cheb_tracer_info cheb_empty_report(void)
{
    return (ck_cheb_tracer_info){.estimated_error = DBL_MAX, .boundary_norm = DBL_MAX};
}

static double cheb_roundoff(double operations, double magnitude)
{
    return operations * (DBL_EPSILON * magnitude + DBL_TRUE_MIN);
}

static bool cheb_bounds(ck_cheb_plan *plan)
{
    double largest = 0.0;
    double defect = 0.0;
    for (size_t cell = 0; cell < plan->cells; ++cell) {
        const struct cell_weights w = plan->ad2->weights[cell];
        const double sum = (((w.center + w.east) + w.west) + w.north) + w.south;
        if (!isfinite(sum)) {
            return false;
        }
        largest = fmax(largest, sum);
        defect = fmax(defect, fabs(sum - 1.0));
    }
    const double rho = fmax(1.0, nextafter(largest + 16.0 * DBL_EPSILON * fmax(1.0, largest),
                                           INFINITY));
    plan->info.rho = rho;
    plan->info.constant_defect = defect + 16.0 * DBL_EPSILON * rho;
    return isfinite(rho) && isfinite(plan->info.constant_defect);
}

static void cheb_walk(ck_cheb_plan *plan)
{
    const size_t degree = plan->options.degree;
    double a[CHEB_MAX_DEGREE + 1] = {1.0};
    double b[CHEB_MAX_DEGREE + 1];
    double *current = a;
    double *next = b;
    double escape = 0.0;
    for (size_t k = 0; k < plan->info.ad2.steps; ++k) {
        memset(next, 0, (degree + 1) * sizeof(double));
        next[1] = current[0];
        for (size_t j = 1; j < degree; ++j) {
            const double half = 0.5 * current[j];
            next[j - 1] += half;
            next[j + 1] += half;
        }
        const double half = 0.5 * current[degree];
        next[degree - 1] += half;
        escape += half;
        double *previous = current;
        current = next;
        next = previous;
    }
    memcpy(plan->coefficients, current, (degree + 1) * sizeof(double));
    plan->info.escape_weight = escape + cheb_roundoff(8.0 * (double)plan->info.ad2.steps, 1.0);
    plan->rho_power = pow(plan->info.rho, (double)plan->info.ad2.steps);
}

static double cheb_norm(const double *field, size_t cells)
{
    double largest = 0.0;
    for (size_t cell = 0; cell < cells; ++cell) {
        const double magnitude = fabs(field[cell]);
        if (!isfinite(magnitude)) {
            return INFINITY;
        }
        if (magnitude > largest) {
            largest = magnitude;
        }
    }
    return largest;
}

static double cheb_mean(const double *input, size_t cells, double norm)
{
    const double scale = norm > DBL_MAX / (2.0 * (double)cells) ? norm : 1.0;
    double sum = 0.0;
    double correction = 0.0;
    for (size_t cell = 0; cell < cells; ++cell) {
        const double value = (scale == 1.0 ? input[cell] : input[cell] / scale) - correction;
        const double next = sum + value;
        correction = (next - sum) - value;
        sum = next;
    }
    return (sum / (double)cells) * scale;
}

static inline double cheb_cell(struct cell_weights w, double center, double east, double west,
                               double north, double south, double previous)
{
    double applied = w.center * center;
    applied += w.east * east;
    applied += w.west * west;
    applied += w.north * north;
    applied += w.south * south;
    return 2.0 * applied - previous;
}

static void cheb_recur(const ck_cheb_plan *plan, const double *restrict previous,
                       const double *restrict current, double *restrict next)
{
    const size_t n = plan->ad2->n;
    for (size_t y = 0; y < n; ++y) {
        const size_t north_y = y + 1 == n ? 0 : y + 1;
        const size_t south_y = y == 0 ? n - 1 : y - 1;
        const double *row = current + y * n;
        const double *north = current + north_y * n;
        const double *south = current + south_y * n;
        const double *before = previous + y * n;
        const struct cell_weights *weights = plan->ad2->weights + y * n;
        double *after = next + y * n;
        after[0] = cheb_cell(weights[0], row[0], row[1], row[n - 1], north[0], south[0], before[0]);
        for (size_t x = 1; x < n - 1; ++x) {
            after[x] = cheb_cell(weights[x], row[x], row[x + 1], row[x - 1],
                                 north[x], south[x], before[x]);
        }
        const size_t x = n - 1;
        after[x] = cheb_cell(weights[x], row[x], row[0], row[x - 1], north[x], south[x], before[x]);
    }
}

static void cheb_accumulate(double *restrict sum, const double *restrict vector,
                            size_t cells, double coefficient)
{
    for (size_t cell = 0; cell < cells; ++cell) {
        sum[cell] += coefficient * vector[cell];
    }
}

static ck_cheb_reason cheb_check_basis(double norm, double limit)
{
    if (!isfinite(norm)) {
        return CK_CHEB_REASON_NONFINITE;
    }
    return norm > limit ? CK_CHEB_REASON_GROWTH : CK_CHEB_REASON_NONE;
}

static ck_cheb_reason cheb_approximate(const ck_cheb_plan *plan, const ck_ad2_plan *scalar,
                                       const double *input, double *sum, size_t tracer,
                                       ck_cheb_observer observer, void *context,
                                       ck_cheb_tracer_info *report)
{
    const size_t cells = plan->cells;
    const size_t degree = plan->options.degree;
    const double q = cheb_norm(input, cells);
    const double mean = cheb_mean(input, cells, q);
    const double input_scale = fmax(q, 1.0);
    const double limit = input_scale > DBL_MAX / 1e10 ? DBL_MAX : 1e10 * input_scale;
    const double rho = plan->info.rho;
    const double rho_power = plan->rho_power;
    const double steps = (double)plan->info.ad2.steps;
    double *previous = plan->scratch;
    double *current = previous + cells;
    double *next = current + cells;

    if (!isfinite(mean) || !isfinite(rho_power)) {
        return CK_CHEB_REASON_NONFINITE;
    }
    report->mean = mean;
    for (size_t cell = 0; cell < cells; ++cell) {
        previous[cell] = input[cell] - mean;
    }
    double previous_norm = cheb_norm(previous, cells);
    ck_cheb_reason reason = cheb_check_basis(previous_norm, limit);
    if (reason != CK_CHEB_REASON_NONE) {
        return reason;
    }
    if (observer != NULL) {
        observer(tracer, 0, previous, cells, context);
    }
    for (size_t cell = 0; cell < cells; ++cell) {
        sum[cell] = plan->coefficients[0] * previous[cell];
    }

    report->degree = 1;
    step(scalar, previous, current);
    double current_norm = cheb_norm(current, cells);
    reason = cheb_check_basis(current_norm, limit);
    if (reason != CK_CHEB_REASON_NONE) {
        return reason;
    }
    if (observer != NULL) {
        observer(tracer, 1, current, cells, context);
    }
    cheb_accumulate(sum, current, cells, plan->coefficients[1]);
    double max_norm = fmax(previous_norm, current_norm);
    /* Each row has five nonzero slots. The operation allowance includes
     * the five products, four additions, and the recurrence operations. */
    double local = cheb_roundoff(32.0, rho * previous_norm);
    for (size_t j = 1; j <= degree; ++j) {
        report->degree = j < degree ? j + 1 : degree;
        cheb_recur(plan, previous, current, next);
        const double next_norm = cheb_norm(next, cells);
        reason = cheb_check_basis(next_norm, limit);
        if (reason != CK_CHEB_REASON_NONE) {
            return reason;
        }
        if (observer != NULL) {
            observer(tracer, j + 1, next, cells, context);
        }
        if (j < degree) {
            cheb_accumulate(sum, next, cells, plan->coefficients[j + 1]);
        }
        local = fmax(local, cheb_roundoff(32.0, 2.0 * rho * current_norm + previous_norm));
        max_norm = fmax(max_norm, next_norm);
        double *reuse = previous;
        previous = current;
        current = next;
        next = reuse;
        previous_norm = current_norm;
        current_norm = next_norm;
    }

    const double initial = cheb_roundoff(4.0, q + fabs(mean));
    const double reconstruction = cheb_roundoff(4.0 * steps, max_norm) +
                                  cheb_roundoff(4.0 * (double)degree + 12.0,
                                               fabs(mean) + 2.0 * max_norm);
    const double repeated = cheb_roundoff(32.0 * steps, rho_power * q);
    const double propagated = initial + steps * (fabs(mean) * plan->info.constant_defect + local);
    const double escape = plan->info.escape_weight;
    const double estimate = rho_power * (propagated + escape * current_norm + repeated) +
                            reconstruction;
    if (!isfinite(estimate) || estimate == DBL_MAX) {
        return CK_CHEB_REASON_NONFINITE;
    }
    const double fixed = rho_power * (propagated + repeated) + reconstruction;
    report->estimated_error = estimate;
    report->boundary_norm = current_norm;
    report->boundary_ceiling = fmin(DBL_MAX, fmax(0.0, plan->options.tolerance - fixed) /
                                            (rho_power * escape));
    if (estimate > plan->options.tolerance) {
        return CK_CHEB_REASON_TOLERANCE;
    }
    for (size_t cell = 0; cell < cells; ++cell) {
        sum[cell] += mean;
    }
    if (!all_finite(sum, cells)) {
        report->estimated_error = DBL_MAX;
        return CK_CHEB_REASON_NONFINITE;
    }
    return CK_CHEB_REASON_NONE;
}

static ck_ad2_status ck_cheb_create_with_builder(const ck_ad2_config *config,
                                                const ck_cheb_options *options,
                                                ck_cheb_plan **out, weight_builder builder)
{
    if (out == NULL) {
        return CK_AD2_INVALID;
    }
    *out = NULL;
    const ck_cheb_options defaults = {0.001, 56};
    if (options == NULL) {
        options = &defaults;
    }
    if (builder == NULL || options->degree == 0 || options->degree > CHEB_MAX_DEGREE ||
        options->tolerance < 0.0) {
        return CK_AD2_INVALID;
    }
    if (!isfinite(options->tolerance)) {
        return CK_AD2_NONFINITE;
    }
    ck_ad2_plan *ad2 = NULL;
    const ck_ad2_status status = create_plan(config, &ad2, builder);
    if (status != CK_AD2_OK) {
        return status;
    }
    ck_cheb_plan *plan = calloc(1, sizeof(*plan));
    if (plan == NULL) {
        ck_ad2_plan_destroy(ad2);
        return CK_AD2_ALLOC;
    }
    plan->ad2 = ad2;
    plan->options = *options;
    plan->info.ad2 = ad2->info;
    plan->info.degree = options->degree;
    plan->info.estimated_error = DBL_MAX;
    plan->cells = ad2->n * ad2->n;
    plan->eligible = ad2->info.steps > options->degree + 1 && ad2->info.steps <= CHEB_MAX_STEPS;
    size_t report_bytes, scratch_bytes;
    if (!checked_product(ad2->batch, sizeof(ck_cheb_tracer_info), &report_bytes) ||
        !checked_product(plan->cells, CHEB_FIELDS * sizeof(double), &scratch_bytes)) {
        ck_cheb_plan_destroy(plan);
        return CK_AD2_INVALID;
    }
    if (!cheb_bounds(plan)) {
        ck_cheb_plan_destroy(plan);
        return CK_AD2_NONFINITE;
    }
    plan->tracers = malloc(report_bytes);
    if (plan->eligible) {
        plan->scratch = malloc(scratch_bytes);
        cheb_walk(plan);
    }
    if (plan->tracers == NULL || (plan->eligible && plan->scratch == NULL)) {
        ck_cheb_plan_destroy(plan);
        return CK_AD2_ALLOC;
    }
    for (size_t b = 0; b < ad2->batch; ++b) {
        plan->tracers[b] = cheb_empty_report();
    }
    *out = plan;
    return CK_AD2_OK;
}

ck_ad2_status ck_cheb_plan_create(const ck_ad2_config *config, const ck_cheb_options *options,
                                 ck_cheb_plan **out)
{
    return ck_cheb_create_with_builder(config, options, out, centered_weights);
}

ck_cheb_info ck_cheb_plan_info(const ck_cheb_plan *plan)
{
    return plan == NULL ? (ck_cheb_info){0} : plan->info;
}

ck_cheb_tracer_info ck_cheb_plan_tracer_info(const ck_cheb_plan *plan, size_t tracer)
{
    if (plan == NULL || tracer >= plan->ad2->batch) {
        return cheb_empty_report();
    }
    return plan->tracers[tracer];
}

ck_ad2_status ck_cheb_solve_observed(ck_cheb_plan *plan, const double *initial, double *out,
                                    ck_cheb_observer observer, void *context)
{
    if (plan == NULL) {
        return CK_AD2_INVALID;
    }
    ck_ad2_plan *ad2 = plan->ad2;
    const size_t batch = ad2->batch;
    plan->info.estimated_error = DBL_MAX;
    plan->info.chebyshev_tracers = 0;
    plan->info.fallback_tracers = 0;
    for (size_t b = 0; b < batch; ++b) {
        plan->tracers[b] = cheb_empty_report();
    }
    if (initial == NULL || out == NULL) {
        return CK_AD2_INVALID;
    }
    if (!plan->eligible) {
        for (size_t b = 0; b < batch; ++b) {
            plan->tracers[b].last_used = CK_CHEB_REPEATED;
            plan->tracers[b].reason = CK_CHEB_REASON_HORIZON;
        }
        plan->info.fallback_tracers = batch;
        return ck_ad2_solve(ad2, initial, out);
    }
    if (!all_finite(initial, ad2->field_values)) {
        return CK_AD2_NONFINITE;
    }

    const size_t cells = plan->cells;
    ck_ad2_plan scalar = *ad2;
    scalar.batch = 1;
    scalar.row_values = scalar.n;
    scalar.field_values = cells;
    scalar.first = plan->scratch;
    scalar.second = scalar.first + cells;
    double *sum = plan->scratch + 3 * cells;
    double *sample = sum + cells;
    double max_estimate = 0.0;
    for (size_t b = 0; b < batch; ++b) {
        const double *input = initial;
        if (batch != 1) {
            for (size_t cell = 0; cell < cells; ++cell) {
                sample[cell] = initial[cell * batch + b];
            }
            input = sample;
        }
        ck_cheb_tracer_info *report = &plan->tracers[b];
        report->reason = cheb_approximate(plan, &scalar, input, sum, b, observer, context, report);
        if (report->reason == CK_CHEB_REASON_NONE) {
            report->last_used = CK_CHEB_CHEBYSHEV;
            ++plan->info.chebyshev_tracers;
        } else {
            report->last_used = CK_CHEB_REPEATED;
            ++plan->info.fallback_tracers;
            const ck_ad2_status status = ck_ad2_solve(&scalar, input, sum);
            if (status != CK_AD2_OK) {
                return status;
            }
        }
        max_estimate = fmax(max_estimate, report->estimated_error);
        for (size_t cell = 0; cell < cells; ++cell) {
            ad2->first[cell * batch + b] = sum[cell];
        }
    }
    plan->info.estimated_error = max_estimate;
    memcpy(out, ad2->first, ad2->field_values * sizeof(double));
    return CK_AD2_OK;
}

ck_ad2_status ck_cheb_solve(ck_cheb_plan *plan, const double *initial, double *out)
{
    return ck_cheb_solve_observed(plan, initial, out, NULL, NULL);
}

void ck_cheb_plan_destroy(ck_cheb_plan *plan)
{
    if (plan != NULL) {
        free(plan->tracers);
        free(plan->scratch);
        ck_ad2_plan_destroy(plan->ad2);
        free(plan);
    }
}
