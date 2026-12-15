#include "ck_ad3_internal.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   DBL_MIN_EXP == -1021 && sizeof(double) == 8 && FLT_EVAL_METHOD == 0,
               "CK AD3 requires binary64 operations");

static const double margin = 64 * DBL_EPSILON;
static const uint64_t dimension_limit = UINT64_C(1) << 24;
static const uint64_t repeated_limit = UINT64_C(1) << 32;

static bool all_finite(const double *field, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        if (!isfinite(field[i])) {
            return false;
        }
    }
    return true;
}

static bool admissible_field(const double *field, size_t cells)
{
    const double limit = DBL_MAX / (64 * (double)cells);
    for (size_t i = 0; i < cells; ++i) {
        if (!(fabs(field[i]) <= limit)) {
            return false;
        }
    }
    return true;
}

static double scaled_product(double coefficient, double dt, double metric)
{
    int a, b, c;
    const double x = frexp(coefficient, &a), y = frexp(dt, &b), z = frexp(metric, &c);
    return scalbn((x * y) * z, a + b + c);
}

static ck_ad3_status scaled_coefficients(const ck_ad3_config *config, ck_ad3_scaled *scaled)
{
    const double *D = config->D;
    if (!all_finite(config->a, 3) || !all_finite(D, 9)) {
        return CK_AD3_NONFINITE;
    }
    const double n = (double)config->n;
    const unsigned row[3] = {0, 0, 1}, col[3] = {1, 2, 2};
    double half_pairs[3];
    for (size_t p = 0; p < 3; ++p) {
        const double a = D[3 * row[p] + col[p]], b = D[3 * col[p] + row[p]];
        const double full = a + b;
        if (isfinite(full)) {
            half_pairs[p] = full * 0.5;
            scaled->mixed[p] = scaled_product(full, config->dt, n * n);
        } else {
            half_pairs[p] = a * 0.5 + b * 0.5;
            scaled->mixed[p] = scaled_product(half_pairs[p], config->dt, 2 * n * n);
        }
    }
    const unsigned first[3] = {0, 0, 1}, second[3] = {1, 2, 2};
    double bound = 0;
    for (size_t i = 0; i < 3; ++i) {
        const double diagonal = D[4 * i];
        if (diagonal <= 0) {
            return CK_AD3_TENSOR;
        }
        const double fraction = fabs(half_pairs[first[i]]) / diagonal + fabs(half_pairs[second[i]]) / diagonal;
        const double tiny = (4 * DBL_TRUE_MIN) / diagonal;
        if (!(fraction + tiny < 1 - margin)) {
            return CK_AD3_TENSOR;
        }
        scaled->diffusion[i] = scaled_product(diagonal, config->dt, n * n);
        scaled->advection[i] = scaled_product(config->a[i], config->dt, n);
        bound += 4 * scaled->diffusion[i] + fabs(scaled->advection[i]) + fabs(scaled->mixed[i]);
    }
    return bound <= 1 - margin ? CK_AD3_OK : CK_AD3_STABILITY;
}

static ck_ad3_status prepare(const ck_ad3_config *config, size_t *cells, ck_ad3_scaled *scaled)
{
    if (config == NULL || config->n < 4 || config->steps == 0 || config->dt <= 0) {
        return CK_AD3_INVALID;
    }
    if (!isfinite(config->dt)) {
        return CK_AD3_NONFINITE;
    }
    const size_t n = config->n;
    if (n > SIZE_MAX / n / n || config->steps > SIZE_MAX / 3 ||
        !isfinite((double)config->steps * config->dt)) {
        return CK_AD3_OVERFLOW;
    }
    *cells = n * n * n;
    if (*cells > dimension_limit || config->steps > dimension_limit) {
        return CK_AD3_WORK_LIMIT;
    }
    return scaled_coefficients(config, scaled);
}

static ck_ad3_row native_row(const ck_ad3_scaled *scaled)
{
    ck_ad3_row row = {.center = -2 * (scaled->diffusion[0] + scaled->diffusion[1] + scaled->diffusion[2])};
    for (size_t i = 0; i < 3; ++i) {
        row.minus[i] = scaled->diffusion[i] + 0.5 * scaled->advection[i];
        row.plus[i] = scaled->diffusion[i] - 0.5 * scaled->advection[i];
        row.cross[i] = 0.25 * scaled->mixed[i];
    }
    return row;
}

typedef struct {
    const double *center, *south, *north, *down, *up;
    const double *down_south, *up_south, *down_north, *up_north;
} row_views;

static inline double evaluate(const ck_ad3_row *weight, row_views r,
                              size_t x, size_t xm, size_t xp, unsigned terms)
{
    double result = weight->center * r.center[x] + weight->minus[0] * r.center[xm] +
                    weight->plus[0] * r.center[xp] + weight->minus[1] * r.south[x] +
                    weight->plus[1] * r.north[x] + weight->minus[2] * r.down[x] +
                    weight->plus[2] * r.up[x];
    if (terms & 1) {
        const double w = weight->cross[0];
        result += (w * r.north[xp] - w * r.north[xm]) + (w * r.south[xm] - w * r.south[xp]);
    }
    if (terms & 2) {
        const double w = weight->cross[1];
        result += (w * r.up[xp] - w * r.up[xm]) + (w * r.down[xm] - w * r.down[xp]);
    }
    if (terms & 4) {
        const double w = weight->cross[2];
        result += (w * r.up_north[x] - w * r.down_north[x]) + (w * r.down_south[x] - w * r.up_south[x]);
    }
    return result;
}

static inline void stencil_line(const ck_ad3_row *weight, row_views view, size_t n,
                                double *restrict output, unsigned terms)
{
    output[0] = evaluate(weight, view, 0, n - 1, 1, terms);
    for (size_t x = 1; x + 1 < n; ++x) {
        output[x] = evaluate(weight, view, x, x - 1, x + 1, terms);
    }
    output[n - 1] = evaluate(weight, view, n - 1, n - 2, 0, terms);
}

static void stencil(const ck_ad3_config *config, const double *restrict field,
                    double *restrict delta, void *context)
{
    const ck_ad3_row weight = *(const ck_ad3_row *)context;
    const unsigned terms = (weight.cross[0] != 0) + 2 * (weight.cross[1] != 0) + 4 * (weight.cross[2] != 0);
    const size_t n = config->n, plane = n * n;
    for (size_t z = 0; z < n; ++z) {
        const size_t at = z * plane;
        const size_t lower = (z == 0 ? n - 1 : z - 1) * plane;
        const size_t upper = (z + 1 == n ? 0 : z + 1) * plane;
        for (size_t y = 0; y < n; ++y) {
            const size_t row = y * n;
            const size_t south = (y == 0 ? n - 1 : y - 1) * n;
            const size_t north = (y + 1 == n ? 0 : y + 1) * n;
            const row_views view = {field + at + row, field + at + south, field + at + north,
                                    field + lower + row, field + upper + row, field + lower + south,
                                    field + upper + south, field + lower + north, field + upper + north};
            double *output = delta + at + row;
            /* Dispatch once per row so each inner loop uses fixed terms. */
            switch (terms) {
            case 0: stencil_line(&weight, view, n, output, 0); break;
            case 1: stencil_line(&weight, view, n, output, 1); break;
            case 2: stencil_line(&weight, view, n, output, 2); break;
            case 3: stencil_line(&weight, view, n, output, 3); break;
            case 4: stencil_line(&weight, view, n, output, 4); break;
            case 5: stencil_line(&weight, view, n, output, 5); break;
            case 6: stencil_line(&weight, view, n, output, 6); break;
            case 7: stencil_line(&weight, view, n, output, 7); break;
            }
        }
    }
}

static bool repeat_eligible(const ck_ad3_config *config, size_t cells)
{
    return config->steps <= repeated_limit / cells;
}

static void stage(size_t cells, const double *base, const double *previous, double weight,
                  double *restrict delta)
{
    for (size_t i = 0; i < cells; ++i) {
        const double value = previous[i] + delta[i];
        delta[i] = base[i] + weight * (value - base[i]);
    }
}

static ck_ad3_status run_repeated(const ck_ad3_config *config, size_t cells, const double *initial,
                                  double *out, ck_ad3_stats *stats, ck_ad3_rhs rhs, void *context)
{
    const size_t bytes = cells * sizeof(*initial);
    double *work = malloc(3 * bytes);
    if (work == NULL) {
        return CK_AD3_ALLOC;
    }
    double *base = work, *first = work + cells, *second = work + 2 * cells;
    memcpy(base, initial, bytes);
    stats->executed = CK_AD3_REPEAT;
    for (size_t step = 0; step < config->steps; ++step) {
        rhs(config, base, first, context);
        for (size_t i = 0; i < cells; ++i) {
            first[i] += base[i];
        }
        rhs(config, first, second, context);
        stage(cells, base, first, 0.25, second);
        rhs(config, second, first, context);
        stage(cells, base, second, 2.0 / 3, first);
        double *old = base;
        base = first;
        first = old;
    }
    stats->rhs_evaluations = 3 * config->steps;
    const bool finite = all_finite(base, cells);
    if (finite) {
        memcpy(out, base, bytes);
        stats->steps = config->steps;
    }
    free(work);
    return finite ? CK_AD3_OK : CK_AD3_NONFINITE;
}

static size_t bit_length(size_t value)
{
    size_t bits = 0;
    for (; value != 0; value >>= 1) {
        ++bits;
    }
    return bits;
}

static bool fourier_eligible(size_t n)
{
    return n >= 8 && (n & (n - 1)) == 0;
}

static double auto_threshold(const ck_ad3_config *config)
{
    return fourier_eligible(config->n) ?
        8.0 * (double)(bit_length(config->n) - 1) + 2.0 * (double)bit_length(config->steps) : 0;
}

ck_ad3_status ck_ad3_solve(const ck_ad3_config *config, ck_ad3_policy policy,
                           const double *initial, double *out, ck_ad3_stats *stats)
{
    if (stats == NULL) {
        return CK_AD3_INVALID;
    }
    *stats = (ck_ad3_stats){0};
    if (initial == NULL || out == NULL || policy < CK_AD3_AUTO || policy > CK_AD3_FOURIER) {
        return CK_AD3_INVALID;
    }
    size_t cells;
    ck_ad3_scaled scaled;
    ck_ad3_status status = prepare(config, &cells, &scaled);
    if (status != CK_AD3_OK) {
        return status;
    }
    const bool eligible = fourier_eligible(config->n);
    const double threshold = auto_threshold(config);
    const bool spectral = policy == CK_AD3_FOURIER ||
        (policy == CK_AD3_AUTO && eligible && (double)config->steps > threshold);
    stats->dt = config->dt;
    stats->auto_threshold = threshold;
    if (policy == CK_AD3_FOURIER && !eligible) {
        stats->reason = CK_AD3_REASON_GRID;
        return CK_AD3_INELIGIBLE;
    }
    if (!spectral && !repeat_eligible(config, cells)) {
        return CK_AD3_WORK_LIMIT;
    }
    if (!admissible_field(initial, cells)) {
        return CK_AD3_NONFINITE;
    }
    stats->reason = policy != CK_AD3_AUTO ? CK_AD3_REASON_FORCED :
        spectral ? CK_AD3_REASON_AUTO_FOURIER : eligible ? CK_AD3_REASON_COST : CK_AD3_REASON_GRID;
    if (spectral) {
        status = ck_ad3_run_fourier(config, cells, &scaled, initial, out, stats);
        if (status == CK_AD3_OK || policy == CK_AD3_FOURIER) {
            return status;
        }
        stats->reason = status == CK_AD3_ALLOC ? CK_AD3_REASON_FFT_ALLOC : CK_AD3_REASON_FFT_NONFINITE;
        if (!repeat_eligible(config, cells)) {
            return CK_AD3_WORK_LIMIT;
        }
    }
    ck_ad3_row row = native_row(&scaled);
    return run_repeated(config, cells, initial, out, stats, stencil, &row);
}

static ck_ad3_status prepare_repeat(const ck_ad3_config *config, const double *initial,
                                    double *out, ck_ad3_stats *stats, size_t *cells)
{
    if (stats == NULL) {
        return CK_AD3_INVALID;
    }
    *stats = (ck_ad3_stats){0};
    if (initial == NULL || out == NULL) {
        return CK_AD3_INVALID;
    }
    ck_ad3_scaled scaled;
    ck_ad3_status status = prepare(config, cells, &scaled);
    if (status != CK_AD3_OK) {
        return status;
    }
    if (!repeat_eligible(config, *cells)) {
        return CK_AD3_WORK_LIMIT;
    }
    if (!admissible_field(initial, *cells)) {
        return CK_AD3_NONFINITE;
    }
    stats->dt = config->dt;
    stats->auto_threshold = auto_threshold(config);
    stats->reason = CK_AD3_REASON_FORCED;
    return CK_AD3_OK;
}

ck_ad3_status ck_ad3_solve_repeated_with(const ck_ad3_config *config, const double *initial,
                                       double *out, ck_ad3_stats *stats, ck_ad3_rhs rhs, void *context)
{
    size_t cells;
    const ck_ad3_status status = prepare_repeat(config, initial, out, stats, &cells);
    if (status != CK_AD3_OK || rhs == NULL) {
        return status != CK_AD3_OK ? status : CK_AD3_INVALID;
    }
    return run_repeated(config, cells, initial, out, stats, rhs, context);
}

ck_ad3_status ck_ad3_solve_repeated_row_with(const ck_ad3_config *config, const double *initial,
                                           double *out, ck_ad3_stats *stats, ck_ad3_row_builder build,
                                           void *context)
{
    size_t cells;
    ck_ad3_status status = prepare_repeat(config, initial, out, stats, &cells);
    if (status != CK_AD3_OK || build == NULL) {
        return status != CK_AD3_OK ? status : CK_AD3_INVALID;
    }
    ck_ad3_row row = {0};
    status = build(config, &row, context);
    if (status != CK_AD3_OK) {
        return status;
    }
    if (!isfinite(row.center) || !all_finite(row.minus, 3) ||
        !all_finite(row.plus, 3) || !all_finite(row.cross, 3)) {
        return CK_AD3_NONFINITE;
    }
    return run_repeated(config, cells, initial, out, stats, stencil, &row);
}
