#include "ck_krylov.h"

#ifndef CK_KRYLOV_AD2_INCLUDED
#include "ck_ad2.c"
#endif

enum { KRYLOV_LIMIT = 64 };

struct ck_krylov_plan {
    ck_ad2_plan *ad2;
    ck_krylov_info info;
    ck_krylov_options options;
    double constant_defect;
    size_t cells;
    ck_krylov_tracer_info *tracers;
    double *basis;
    double *sample;
    double *applied;
    double *work;
    double *residual;
    double h[KRYLOV_LIMIT][KRYLOV_LIMIT];
    double basis_max[KRYLOV_LIMIT];
    double defect[KRYLOV_LIMIT];
};

/* Absolute roundoff allowance. This includes a floor for subnormal operations. */
static double krylov_roundoff(double magnitude, double operation_count)
{
    return operation_count * (DBL_EPSILON * magnitude + DBL_TRUE_MIN);
}

static void krylov_row_bounds(ck_krylov_plan *plan)
{
    double rho = 0.0;
    double constant_defect = 0.0;
    for (size_t i = 0; i < plan->cells; ++i) {
        const struct cell_weights w = plan->ad2->weights[i];
        const double row = (((w.center + w.east) + w.west) + w.north) + w.south;
        const double defect = fabs(row - 1.0) + krylov_roundoff(row + 1.0, 10.0);
        if (!isfinite(row) || !isfinite(defect)) {
            plan->info.rho = DBL_MAX;
            plan->constant_defect = DBL_MAX;
            return;
        }
        rho = fmax(rho, row);
        constant_defect = fmax(constant_defect, defect);
    }
    const double bound = rho == 0.0 ? 0.0 : nextafter(rho + krylov_roundoff(rho, 8.0), INFINITY);
    plan->info.rho = isfinite(bound) ? bound : DBL_MAX;
    plan->constant_defect = constant_defect;
}

static double krylov_max_abs(const double *x, size_t cells)
{
    double largest = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        if (!isfinite(x[i])) {
            return INFINITY;
        }
        largest = fmax(largest, fabs(x[i]));
    }
    return largest;
}

static double krylov_norm(const double *x, size_t cells, double scale)
{
    if (scale == 0.0 || !isfinite(scale)) {
        return scale;
    }
    double squared = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        const double value = x[i] / scale;
        squared += value * value;
    }
    return scale * sqrt(squared);
}

static double krylov_mean(const double *x, size_t cells, double max_abs)
{
    /* Scale only when the ordinary sum could overflow. */
    const double scale = max_abs > DBL_MAX / (2.0 * (double)cells) ? max_abs : 1.0;
    double sum = 0.0;
    double correction = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        const double value = (scale == 1.0 ? x[i] : x[i] / scale) - correction;
        const double next = sum + value;
        correction = (next - sum) - value;
        sum = next;
    }
    return (sum / (double)cells) * scale;
}

static double krylov_center(double *x, size_t cells)
{
    const double largest = krylov_max_abs(x, cells);
    if (largest == 0.0 || !isfinite(largest)) {
        return largest;
    }
    const double mean = krylov_mean(x, cells, largest);
    for (size_t i = 0; i < cells; ++i) {
        x[i] -= mean;
    }
    return krylov_max_abs(x, cells);
}

static double krylov_dot(const double *x, const double *y, size_t cells)
{
    double sum = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        sum += x[i] * y[i];
    }
    return sum;
}

static void krylov_axpy(double *restrict x, const double *restrict y, size_t cells, double multiplier)
{
    for (size_t i = 0; i < cells; ++i) {
        x[i] += multiplier * y[i];
    }
}

static double krylov_initial_error(ck_krylov_plan *plan, double beta, double mean, double max_sample)
{
    double largest = 0.0;
    for (size_t i = 0; i < plan->cells; ++i) {
        plan->basis[i] = plan->residual[i] / beta;
        const double gap = (plan->sample[i] - mean) - beta * plan->basis[i];
        largest = fmax(largest, fabs(gap));
    }
    plan->basis_max[0] = krylov_max_abs(plan->basis, plan->cells);
    const double magnitude = max_sample + fabs(mean) + beta * plan->basis_max[0];
    return largest + krylov_roundoff(magnitude, 8.0);
}

/* Complete one Arnoldi column. Measure its defect against the actual stored
 * basis and projection. The trailing defect excludes the next basis vector. */
static bool krylov_column(ck_krylov_plan *plan, const ck_ad2_plan *scalar, size_t col,
                           double *trailing, bool *has_next)
{
    const size_t cells = plan->cells;
    const double *v = plan->basis + col * cells;
    double *h = plan->h[col];
    step(scalar, v, plan->applied);
    memcpy(plan->work, plan->applied, cells * sizeof(double));

    /* A second orthogonalization pass limits loss of orthogonality. */
    for (size_t row = 0; row <= col; ++row) {
        h[row] = 0.0;
    }
    for (unsigned pass = 0; pass < 2; ++pass) {
        for (size_t row = 0; row <= col; ++row) {
            const double *basis_row = plan->basis + row * cells;
            const double correction = krylov_dot(basis_row, plan->work, cells);
            if (!isfinite(correction)) {
                return false;
            }
            h[row] += correction;
            krylov_axpy(plan->work, basis_row, cells, -correction);
        }
    }

    memcpy(plan->residual, plan->applied, cells * sizeof(double));
    double magnitude = plan->info.rho * plan->basis_max[col];
    for (size_t row = 0; row <= col; ++row) {
        krylov_axpy(plan->residual, plan->basis + row * cells, cells, -h[row]);
        magnitude += fabs(h[row]) * plan->basis_max[row];
    }
    *trailing = krylov_max_abs(plan->residual, cells) +
                krylov_roundoff(magnitude, 2.0 * (double)col + 20.0);
    if (!isfinite(*trailing)) {
        return false;
    }
    if (col + 1 == plan->options.max_degree) {
        *has_next = false;
        return true;
    }

    /* Keep the new basis vector in the mean-zero subspace. The measured
     * defect below includes any mean removed from A applied to the basis. */
    const double max_work = krylov_center(plan->work, cells);
    const double norm = krylov_norm(plan->work, cells, max_work);
    if (!isfinite(norm)) {
        return false;
    }
    *has_next = norm > 0.0;
    if (!*has_next) {
        return true;
    }

    const size_t next = col + 1;
    double *next_basis = plan->basis + next * cells;
    for (size_t i = 0; i < cells; ++i) {
        next_basis[i] = plan->work[i] / norm;
    }
    h[next] = norm;
    plan->basis_max[next] = krylov_max_abs(next_basis, cells);
    krylov_axpy(plan->residual, next_basis, cells, -norm);
    magnitude += norm * plan->basis_max[next];
    plan->defect[col] = krylov_max_abs(plan->residual, cells) +
                        krylov_roundoff(magnitude, 2.0 * (double)col + 22.0);
    return isfinite(plan->defect[col]);
}

/* Bound the repeated binary64 result's deviation from exact stored A^k. */
static double krylov_repeat_allowance(const ck_krylov_plan *plan, double max_sample)
{
    const double rho = plan->info.rho;
    double magnitude = max_sample;
    double bound = 0.0;
    for (size_t k = 0; k < plan->info.ad2.steps; ++k) {
        const double exact_scale = rho * magnitude;
        const double local = krylov_roundoff(exact_scale, 16.0);
        bound = rho * bound + local;
        magnitude = exact_scale + local;
        if (!isfinite(bound) || !isfinite(magnitude)) {
            return INFINITY;
        }
    }
    return bound;
}

static double krylov_project(const ck_krylov_plan *plan, size_t m, double beta,
                             double mean, double trailing, double initial_error,
                             double repeat_error, double *coordinates)
{
    double error = initial_error;
    const double constant_error = fabs(mean) * plan->constant_defect;
    coordinates[0] = beta;
    for (size_t i = 1; i < m; ++i) {
        coordinates[i] = 0.0;
    }
    for (size_t k = 0; k < plan->info.ad2.steps; ++k) {
        double next[KRYLOV_LIMIT] = {0.0};
        double absolute[KRYLOV_LIMIT] = {0.0};
        double defect_error = fabs(coordinates[m - 1]) * trailing;
        for (size_t col = 0; col < m; ++col) {
            const size_t rows = col + 1 == m ? m : col + 2;
            if (col + 1 < m) {
                defect_error += fabs(coordinates[col]) * plan->defect[col];
            }
            for (size_t row = 0; row < rows; ++row) {
                const double term = plan->h[col][row] * coordinates[col];
                next[row] += term;
                absolute[row] += fabs(term);
            }
        }
        double coefficient_error = 0.0;
        for (size_t row = 0; row < m; ++row) {
            coefficient_error += plan->basis_max[row] *
                                 krylov_roundoff(absolute[row], 2.0 * (double)m + 8.0);
            coordinates[row] = next[row];
        }
        const double sum = plan->info.rho * error + constant_error +
                           defect_error + coefficient_error;
        error = sum + krylov_roundoff(sum, 4.0 * (double)m + 16.0);
        if (!isfinite(error)) {
            return INFINITY;
        }
    }

    double reconstruction_magnitude = fabs(mean);
    for (size_t i = 0; i < m; ++i) {
        reconstruction_magnitude += fabs(coordinates[i]) * plan->basis_max[i];
    }
    return error + repeat_error +
           krylov_roundoff(reconstruction_magnitude, 2.0 * (double)m + 10.0);
}

static bool krylov_approximate(ck_krylov_plan *plan, const ck_ad2_plan *scalar,
                               ck_krylov_tracer_info *report)
{
    const size_t cells = plan->cells;
    const double max_sample = krylov_max_abs(plan->sample, cells);
    if (max_sample == 0.0) {
        memset(plan->residual, 0, cells * sizeof(double));
        report->estimated_error = 0.0;
        return true;
    }
    if (plan->info.rho == DBL_MAX) {
        return false;
    }
    const double mean = krylov_mean(plan->sample, cells, max_sample);
    for (size_t i = 0; i < cells; ++i) {
        plan->residual[i] = plan->sample[i] - mean;
    }
    const double max_centered = krylov_center(plan->residual, cells);
    const double beta = krylov_norm(plan->residual, cells, max_centered);
    const double repeat_error = krylov_repeat_allowance(plan, max_sample);
    if (!isfinite(beta) || !isfinite(repeat_error)) {
        return false;
    }
    if (beta == 0.0) {
        double gap = 0.0;
        for (size_t i = 0; i < cells; ++i) {
            gap = fmax(gap, fabs(plan->sample[i] - mean));
        }
        double error = gap + krylov_roundoff(max_sample, 4.0);
        const double local_error = fabs(mean) * plan->constant_defect;
        for (size_t k = 0; k < plan->info.ad2.steps; ++k) {
            const double next = plan->info.rho * error + local_error;
            error = next + krylov_roundoff(next, 8.0);
        }
        error += repeat_error;
        if (!isfinite(error) || error == DBL_MAX) {
            return false;
        }
        report->estimated_error = error;
        if (error > plan->options.tolerance) {
            return false;
        }
        for (size_t i = 0; i < cells; ++i) {
            plan->residual[i] = mean;
        }
        return true;
    }
    const double initial_error = krylov_initial_error(plan, beta, mean, max_sample);
    for (size_t col = 0; col < plan->options.max_degree; ++col) {
        bool has_next;
        double trailing;
        const size_t degree = col + 1;
        report->degree = degree;
        if (!krylov_column(plan, scalar, col, &trailing, &has_next)) {
            report->estimated_error = DBL_MAX;
            return false;
        }
        if (degree != 1 && degree % 4 != 0 && has_next) {
            continue;
        }
        double coordinates[KRYLOV_LIMIT];
        const double estimate = krylov_project(plan, degree, beta, mean, trailing, initial_error,
                                               repeat_error, coordinates);
        if (!isfinite(estimate) || estimate == DBL_MAX) {
            report->estimated_error = DBL_MAX;
            return false;
        }
        report->estimated_error = estimate;
        if (estimate <= plan->options.tolerance) {
            memset(plan->residual, 0, cells * sizeof(double));
            for (size_t i = 0; i < degree; ++i) {
                krylov_axpy(plan->residual, plan->basis + i * cells, cells, coordinates[i]);
            }
            for (size_t i = 0; i < cells; ++i) {
                plan->residual[i] += mean;
            }
            if (!all_finite(plan->residual, cells)) {
                report->estimated_error = DBL_MAX;
                return false;
            }
            return true;
        }
        if (!has_next) {
            return false;
        }
    }
    return false;
}

static ck_ad2_status ck_krylov_create_with_builder(const ck_ad2_config *config,
                                                  const ck_krylov_options *options,
                                                  weight_builder builder, ck_krylov_plan **out)
{
    if (out == NULL) {
        return CK_AD2_INVALID;
    }
    *out = NULL;
    if (options == NULL || builder == NULL || options->max_degree == 0 ||
        options->max_degree > KRYLOV_LIMIT || options->tolerance < 0.0) {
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
    const size_t cells = ad2->n * ad2->n;
    size_t storage_values, storage_bytes, report_bytes;
    if (!checked_product(cells, options->max_degree + 4, &storage_values) ||
        !checked_product(storage_values, sizeof(double), &storage_bytes) ||
        !checked_product(ad2->batch, sizeof(ck_krylov_tracer_info), &report_bytes)) {
        ck_ad2_plan_destroy(ad2);
        return CK_AD2_INVALID;
    }
    ck_krylov_plan *plan = calloc(1, sizeof(*plan));
    if (plan == NULL) {
        ck_ad2_plan_destroy(ad2);
        return CK_AD2_ALLOC;
    }
    plan->ad2 = ad2;
    plan->options = *options;
    plan->cells = cells;
    plan->basis = malloc(storage_bytes);
    plan->tracers = malloc(report_bytes);
    if (plan->basis == NULL || plan->tracers == NULL) {
        ck_krylov_plan_destroy(plan);
        return CK_AD2_ALLOC;
    }
    plan->sample = plan->basis + cells * options->max_degree;
    plan->applied = plan->sample + cells;
    plan->work = plan->applied + cells;
    plan->residual = plan->work + cells;
    plan->info.ad2 = ck_ad2_plan_info(ad2);
    krylov_row_bounds(plan);
    plan->info.estimated_error = DBL_MAX;
    for (size_t b = 0; b < ad2->batch; ++b) {
        plan->tracers[b] = (ck_krylov_tracer_info){DBL_MAX, 0, CK_KRYLOV_NOT_RUN};
    }
    *out = plan;
    return CK_AD2_OK;
}

ck_ad2_status ck_krylov_plan_create(const ck_ad2_config *config, const ck_krylov_options *options,
                                   ck_krylov_plan **out)
{
    return ck_krylov_create_with_builder(config, options, centered_weights, out);
}

ck_krylov_info ck_krylov_plan_info(const ck_krylov_plan *plan)
{
    return plan == NULL ? (ck_krylov_info){0} : plan->info;
}

ck_krylov_tracer_info ck_krylov_plan_tracer_info(const ck_krylov_plan *plan, size_t tracer)
{
    if (plan == NULL || tracer >= plan->ad2->batch) {
        return (ck_krylov_tracer_info){DBL_MAX, 0, CK_KRYLOV_NOT_RUN};
    }
    return plan->tracers[tracer];
}

ck_ad2_status ck_krylov_solve(ck_krylov_plan *plan, const double *initial, double *out)
{
    if (plan == NULL) {
        return CK_AD2_INVALID;
    }
    plan->info.estimated_error = DBL_MAX;
    plan->info.degree = 0;
    plan->info.arnoldi_tracers = 0;
    plan->info.fallback_tracers = 0;
    const size_t batch = plan->ad2->batch;
    for (size_t b = 0; b < batch; ++b) {
        plan->tracers[b] = (ck_krylov_tracer_info){DBL_MAX, 0, CK_KRYLOV_NOT_RUN};
    }
    if (initial == NULL || out == NULL) {
        return CK_AD2_INVALID;
    }
    if (!all_finite(initial, plan->ad2->field_values)) {
        return CK_AD2_NONFINITE;
    }

    ck_ad2_plan scalar = *plan->ad2;
    scalar.batch = 1;
    scalar.row_values = scalar.n;
    scalar.field_values = plan->cells;
    scalar.first = plan->applied;
    scalar.second = plan->work;
    double max_estimate = 0.0;
    for (size_t b = 0; b < batch; ++b) {
        for (size_t i = 0; i < plan->cells; ++i) {
            plan->sample[i] = initial[i * batch + b];
        }
        ck_krylov_tracer_info *report = &plan->tracers[b];
        if (krylov_approximate(plan, &scalar, report)) {
            report->last_used = CK_KRYLOV_ARNOLDI;
            ++plan->info.arnoldi_tracers;
        } else {
            report->last_used = CK_KRYLOV_REPEATED;
            ++plan->info.fallback_tracers;
            const ck_ad2_status status = ck_ad2_solve(&scalar, plan->sample, plan->residual);
            if (status != CK_AD2_OK) {
                return status;
            }
        }
        max_estimate = fmax(max_estimate, report->estimated_error);
        if (report->degree > plan->info.degree) {
            plan->info.degree = report->degree;
        }
        for (size_t i = 0; i < plan->cells; ++i) {
            plan->ad2->first[i * batch + b] = plan->residual[i];
        }
    }
    plan->info.estimated_error = max_estimate;
    memcpy(out, plan->ad2->first, plan->ad2->field_values * sizeof(double));
    return CK_AD2_OK;
}

void ck_krylov_plan_destroy(ck_krylov_plan *plan)
{
    if (plan != NULL) {
        free(plan->tracers);
        free(plan->basis);
        ck_ad2_plan_destroy(plan->ad2);
        free(plan);
    }
}
