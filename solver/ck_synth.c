#include "ck_synth.h"

/* Compile this file instead of ck_ad2.c, or set the guard after including
 * ck_ad2.c in the same translation unit for a private coefficient builder. */
#ifndef CK_SYNTH_AD2_INCLUDED
#include "ck_ad2.c"
#endif

_Static_assert(sizeof(ck_synth_backend) == sizeof(int) &&
                   sizeof(ck_synth_reason) == sizeof(int),
               "CK synthesis requires int-sized report enums");

struct synth_complex {
    double re;
    double im;
};

struct ck_synth_plan {
    ck_ad2_plan *ad2;
    ck_synth_info info;
    ck_synth_policy policy;
    ck_synth_reason setup_reason;
    struct synth_complex *buffer;
    struct synth_complex *spectrum;
    struct synth_complex *plane;
    struct synth_complex *line;
    struct synth_complex *roots;
    size_t *bit_reverse;
};

static bool synth_add_size(size_t a, size_t b, size_t *out)
{
    if (b > SIZE_MAX - a) {
        return false;
    }
    *out = a + b;
    return true;
}

static size_t synth_bit_length(size_t value)
{
    size_t bits = 0;
    while (value != 0) {
        value >>= 1;
        ++bits;
    }
    return bits;
}

static bool synth_finite(struct synth_complex z)
{
    return isfinite(z.re) && isfinite(z.im);
}

static struct synth_complex synth_mul(struct synth_complex a, struct synth_complex b)
{
    return (struct synth_complex){
        a.re * b.re - a.im * b.im,
        a.re * b.im + a.im * b.re
    };
}

static bool synth_power(struct synth_complex symbol, size_t steps, struct synth_complex *out)
{
    if (!synth_finite(symbol)) {
        return false;
    }
    struct synth_complex value = {1.0, 0.0};
    while (steps != 0) {
        if ((steps & 1) != 0) {
            value = synth_mul(value, symbol);
            if (!synth_finite(value)) {
                return false;
            }
        }
        steps >>= 1;
        if (steps != 0) {
            symbol = synth_mul(symbol, symbol);
            if (!synth_finite(symbol)) {
                return false;
            }
        }
    }
    *out = value;
    return true;
}

static ck_synth_reason synth_eligibility(const ck_ad2_plan *plan, const ck_ad2_config *config)
{
    const size_t n = plan->n;
    if (n < 8 || (n & (n - 1)) != 0) {
        return CK_SYNTH_REASON_GRID;
    }
    const size_t cells = n * n;
    for (size_t i = 1; i < cells; ++i) {
        if (config->east[i] != config->east[0] || config->north[i] != config->north[0]) {
            return CK_SYNTH_REASON_FACES;
        }
    }
    const struct cell_weights first = plan->weights[0];
    for (size_t i = 1; i < cells; ++i) {
        const struct cell_weights wi = plan->weights[i];
        if (wi.center != first.center || wi.east != first.east || wi.west != first.west ||
            wi.north != first.north || wi.south != first.south) {
            return CK_SYNTH_REASON_WEIGHTS;
        }
    }
    return CK_SYNTH_REASON_NONE;
}

static bool synth_allocate_transform(ck_synth_plan *plan)
{
    const size_t n = plan->ad2->n;
    const size_t cells = n * n;
    size_t plane_count, row_count, complex_count, complex_bytes, permutation_bytes;
    size_t storage, cap_cells, cap_rows, cap;
    if (!checked_product(cells, 2, &plane_count) ||
        !checked_product(n, 2, &row_count) ||
        !synth_add_size(plane_count, row_count, &complex_count) ||
        !checked_product(complex_count, sizeof(*plan->buffer), &complex_bytes) ||
        !checked_product(n, sizeof(*plan->bit_reverse), &permutation_bytes) ||
        !synth_add_size(complex_bytes, permutation_bytes, &storage) ||
        !synth_add_size(storage, sizeof(*plan), &storage) ||
        !checked_product(cells, 64, &cap_cells) ||
        !checked_product(n, 128, &cap_rows) ||
        !synth_add_size(cap_cells, cap_rows, &cap) ||
        !synth_add_size(cap, 4096, &cap) || storage > cap) {
        return false;
    }

    plan->buffer = malloc(complex_bytes);
    plan->bit_reverse = malloc(permutation_bytes);
    if (plan->buffer == NULL || plan->bit_reverse == NULL) {
        return false;
    }
    plan->spectrum = plan->buffer;
    plan->plane = plan->spectrum + cells;
    plan->line = plan->plane + cells;
    plan->roots = plan->line + n;
    return true;
}

static void synth_release_transform(ck_synth_plan *plan)
{
    free(plan->bit_reverse);
    free(plan->buffer);
    plan->bit_reverse = NULL;
    plan->buffer = NULL;
    plan->spectrum = NULL;
    plan->plane = NULL;
    plan->line = NULL;
    plan->roots = NULL;
}

static bool synth_prepare_transform(ck_synth_plan *plan)
{
    const size_t n = plan->ad2->n;
    const size_t quarter = n / 4;
    const double phase = 2.0 * acos(-1.0) / (double)n;
    struct synth_complex *roots = plan->roots;
    roots[0] = (struct synth_complex){1.0, 0.0};
    roots[quarter] = (struct synth_complex){0.0, 1.0};
    roots[2 * quarter] = (struct synth_complex){-1.0, 0.0};
    roots[3 * quarter] = (struct synth_complex){0.0, -1.0};
    for (size_t i = 1; i < quarter; ++i) {
        const double re = cos((double)i * phase);
        const double im = sin((double)i * phase);
        if (!isfinite(re) || !isfinite(im)) {
            return false;
        }
        roots[i] = (struct synth_complex){re, im};
        roots[2 * quarter - i] = (struct synth_complex){-re, im};
        roots[2 * quarter + i] = (struct synth_complex){-re, -im};
        roots[n - i] = (struct synth_complex){re, -im};
    }
    plan->bit_reverse[0] = 0;
    for (size_t i = 1; i < n; ++i) {
        const size_t leading_bit = (i & 1) != 0 ? n / 2 : 0;
        plan->bit_reverse[i] = leading_bit | (plan->bit_reverse[i >> 1] >> 1);
    }

    const struct cell_weights w = plan->ad2->weights[0];
    const double x_even = w.east + w.west;
    const double x_odd = w.east - w.west;
    const double y_even = w.north + w.south;
    const double y_odd = w.north - w.south;
    for (size_t y = 0; y < n; ++y) {
        for (size_t x = 0; x < n; ++x) {
            /* A positive spatial shift has a positive phase in the symbol. */
            const struct synth_complex symbol = {
                w.center + (x_even * roots[x].re + y_even * roots[y].re),
                x_odd * roots[x].im + y_odd * roots[y].im
            };
            if (!synth_power(symbol, plan->ad2->info.steps, &plan->spectrum[y * n + x])) {
                return false;
            }
        }
    }
    return true;
}

static void synth_fft_line(const ck_synth_plan *plan, struct synth_complex *line, bool inverse)
{
    const size_t n = plan->ad2->n;
    for (size_t i = 0; i < n; ++i) {
        const size_t j = plan->bit_reverse[i];
        if (j > i) {
            const struct synth_complex swap = line[i];
            line[i] = line[j];
            line[j] = swap;
        }
    }
    for (size_t half = 1; half < n; half *= 2) {
        const size_t width = 2 * half;
        const size_t stride = n / width;
        for (size_t base = 0; base < n; base += width) {
            for (size_t i = 0; i < half; ++i) {
                const struct synth_complex a = line[base + i];
                struct synth_complex root = plan->roots[i * stride];
                if (!inverse) {
                    root.im = -root.im;
                }
                const struct synth_complex b = synth_mul(line[base + i + half], root);
                line[base + i] = (struct synth_complex){a.re + b.re, a.im + b.im};
                line[base + i + half] = (struct synth_complex){a.re - b.re, a.im - b.im};
            }
        }
    }
}

static bool synth_fft_plane(ck_synth_plan *plan, bool inverse)
{
    const size_t n = plan->ad2->n;
    for (size_t y = 0; y < n; ++y) {
        struct synth_complex *row = plan->plane + y * n;
        synth_fft_line(plan, row, inverse);
        /* Nonfinite butterfly arithmetic propagates through later stages. */
        for (size_t x = 0; x < n; ++x) {
            if (!synth_finite(row[x])) {
                return false;
            }
        }
    }
    for (size_t x = 0; x < n; ++x) {
        for (size_t y = 0; y < n; ++y) {
            plan->line[y] = plan->plane[y * n + x];
        }
        synth_fft_line(plan, plan->line, inverse);
        for (size_t y = 0; y < n; ++y) {
            if (!synth_finite(plan->line[y])) {
                return false;
            }
            plan->plane[y * n + x] = plan->line[y];
        }
    }
    return true;
}

static bool synth_execute_transform(ck_synth_plan *plan, const double *initial)
{
    const size_t n = plan->ad2->n;
    const size_t cells = n * n;
    const size_t batch = plan->ad2->batch;
    const double inverse_cells = 1.0 / (double)cells;
    for (size_t tracer = 0; tracer < batch; ++tracer) {
        for (size_t i = 0; i < cells; ++i) {
            plan->plane[i] = (struct synth_complex){initial[i * batch + tracer], 0.0};
        }
        if (!synth_fft_plane(plan, false)) {
            return false;
        }
        for (size_t i = 0; i < cells; ++i) {
            plan->plane[i] = synth_mul(plan->plane[i], plan->spectrum[i]);
            if (!synth_finite(plan->plane[i])) {
                return false;
            }
        }
        if (!synth_fft_plane(plan, true)) {
            return false;
        }
        for (size_t i = 0; i < cells; ++i) {
            /* The exact inverse is real. The scale 1/n squared is
             * representable, but subnormal results can round. */
            plan->ad2->first[i * batch + tracer] = plan->plane[i].re * inverse_cells;
        }
    }
    return true;
}

static ck_ad2_status ck_synth_create_with_builder(const ck_ad2_config *config,
                                                 ck_synth_policy policy,
                                                 weight_builder builder,
                                                 ck_synth_plan **out)
{
    if (out == NULL) {
        return CK_AD2_INVALID;
    }
    *out = NULL;
    if (builder == NULL || (policy != CK_SYNTH_AUTO && policy != CK_SYNTH_REPEAT_ONLY &&
                            policy != CK_SYNTH_FOURIER_ONLY)) {
        return CK_AD2_INVALID;
    }

    ck_ad2_plan *ad2 = NULL;
    const ck_ad2_status status = create_plan(config, &ad2, builder);
    if (status != CK_AD2_OK) {
        return status;
    }
    const ck_synth_reason eligibility = synth_eligibility(ad2, config);
    if (policy == CK_SYNTH_FOURIER_ONLY && eligibility != CK_SYNTH_REASON_NONE) {
        ck_ad2_plan_destroy(ad2);
        return CK_AD2_INVALID;
    }

    ck_synth_plan *plan = calloc(1, sizeof(*plan));
    if (plan == NULL) {
        ck_ad2_plan_destroy(ad2);
        return CK_AD2_ALLOC;
    }
    plan->ad2 = ad2;
    plan->policy = policy;
    plan->info.ad2 = ck_ad2_plan_info(ad2);
    plan->info.selected = CK_SYNTH_REPEATED;
    plan->info.eligible = eligibility == CK_SYNTH_REASON_NONE;
    const double steps = (double)ad2->info.steps;
    const double power_work = 2.0 * (double)synth_bit_length(ad2->info.steps);
    plan->info.threshold = 8.0 * log2((double)ad2->n) + 4.0 + power_work / (double)ad2->batch;

    if (policy == CK_SYNTH_REPEAT_ONLY) {
        plan->setup_reason = CK_SYNTH_REASON_FORCED_REPEAT;
    } else if (eligibility != CK_SYNTH_REASON_NONE) {
        plan->setup_reason = eligibility;
    } else if (policy == CK_SYNTH_AUTO && steps <= plan->info.threshold) {
        plan->setup_reason = CK_SYNTH_REASON_COST;
    } else if (!synth_allocate_transform(plan)) {
        if (policy == CK_SYNTH_FOURIER_ONLY) {
            ck_synth_plan_destroy(plan);
            return CK_AD2_ALLOC;
        }
        synth_release_transform(plan);
        plan->setup_reason = CK_SYNTH_REASON_STORAGE;
    } else if (!synth_prepare_transform(plan)) {
        if (policy == CK_SYNTH_FOURIER_ONLY) {
            ck_synth_plan_destroy(plan);
            return CK_AD2_NONFINITE;
        }
        synth_release_transform(plan);
        plan->setup_reason = CK_SYNTH_REASON_SPECTRUM;
    } else {
        plan->info.selected = CK_SYNTH_FOURIER;
    }
    plan->info.reason = plan->setup_reason;
    *out = plan;
    return CK_AD2_OK;
}

ck_ad2_status ck_synth_plan_create(const ck_ad2_config *config, ck_synth_policy policy,
                                  ck_synth_plan **out)
{
    return ck_synth_create_with_builder(config, policy, centered_weights, out);
}

ck_synth_info ck_synth_plan_info(const ck_synth_plan *plan)
{
    return plan == NULL ? (ck_synth_info){0} : plan->info;
}

ck_ad2_status ck_synth_solve(ck_synth_plan *plan, const double *initial, double *out)
{
    if (plan == NULL) {
        return CK_AD2_INVALID;
    }
    plan->info.last_used = CK_SYNTH_NOT_RUN;
    plan->info.reason = plan->setup_reason;
    if (initial == NULL || out == NULL) {
        return CK_AD2_INVALID;
    }
    if (plan->info.selected == CK_SYNTH_FOURIER) {
        if (!all_finite(initial, plan->ad2->field_values)) {
            return CK_AD2_NONFINITE;
        }
        plan->info.last_used = CK_SYNTH_FOURIER;
        if (synth_execute_transform(plan, initial)) {
            memcpy(out, plan->ad2->first, plan->ad2->field_values * sizeof(double));
            return CK_AD2_OK;
        }
        plan->info.reason = CK_SYNTH_REASON_ARITHMETIC;
        if (plan->policy == CK_SYNTH_FOURIER_ONLY) {
            return CK_AD2_NONFINITE;
        }
    }
    plan->info.last_used = CK_SYNTH_REPEATED;
    return ck_ad2_solve(plan->ad2, initial, out);
}

void ck_synth_plan_destroy(ck_synth_plan *plan)
{
    if (plan != NULL) {
        synth_release_transform(plan);
        ck_ad2_plan_destroy(plan->ad2);
        free(plan);
    }
}
