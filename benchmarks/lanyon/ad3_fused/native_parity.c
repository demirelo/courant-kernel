/* Untimed native parity cases. Run this executable against one solver image. */
#include "ck_ad3.h"
#include "public_adapter.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void ck_ad3_test_memory_reset(size_t fail);
size_t ck_ad3_test_peak_bytes(void);
size_t ck_ad3_test_live_bytes(void);
size_t ck_ad3_test_allocations(void);

enum provider { direct, derived, automatic, spectral };
enum layout { disjoint, exact_alias, partial_alias };
enum input { impulse, random_signed, signed_zero, subnormal };

static const char *const providers[] = {"direct", "public_derived", "auto", "fourier"};
static const char *const layouts[] = {"disjoint", "exact", "partial"};
static const char *const inputs[] = {"seam_impulse", "random_signed", "signed_zero", "subnormal"};

static void require(int ok, const char *why, const char *label, size_t n, int route, int mask)
{
    if (!ok) {
        fprintf(stderr, "%s: %s n=%zu route=%s mask=%d\n", why, label, n, providers[route], mask);
        exit(1);
    }
}

static ck_ad3_config config(size_t n, size_t steps, int mask)
{
    ck_ad3_config c = {
        .n = n, .steps = steps,
        .a = {3.0 / 8, -5.0 / 16, 1.0 / 4},
        .D = {1.0 / 32, 1.0 / 128, -1.0 / 256,
              -1.0 / 512, 3.0 / 64, 1.0 / 128,
              -1.0 / 512, 1.0 / 256, 1.0 / 64}
    };
    static const int upper[] = {1, 2, 5}, lower[] = {3, 6, 7};
    double mixed = 0.0;
    for (int i = 0; i < 3; ++i) {
        if (!(mask & (1 << i))) {
            c.D[upper[i]] = i == 1 ? 0.0 : 1.0 / 1024;
            c.D[lower[i]] = -c.D[upper[i]];
        }
        mixed += fabs(c.D[upper[i]] + c.D[lower[i]]);
    }
    double width = (double)n;
    double bound = width * (fabs(c.a[0]) + fabs(c.a[1]) + fabs(c.a[2]))
                 + width * width * (4 * (c.D[0] + c.D[4] + c.D[8]) + mixed);
    c.dt = 0.75 / bound;
    return c;
}

static uint64_t advance(uint64_t *state)
{
    uint64_t x = *state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *state = x;
    return x * UINT64_C(2685821657736338717);
}

static void field(double *a, size_t n, enum input input)
{
    size_t cells = n * n * n;
    uint64_t state = UINT64_C(0xf144b5a621adce89) ^ n;
    for (size_t i = 0; i < cells; ++i) {
        switch (input) {
        case impulse:
            a[i] = i == n - 1 ? 1.0 : i == cells - n ? -0.375 : 0.0;
            break;
        case random_signed:
            a[i] = ((int)(advance(&state) & UINT64_C(4095)) - 2048) * 0x1p-11;
            break;
        case signed_zero:
            a[i] = i % 2 == 0 ? 0.0 : -0.0;
            break;
        case subnormal:
            a[i] = ((int)(i % 13) - 6) * DBL_TRUE_MIN;
            break;
        }
    }
}

static void exercise(FILE *bytes, const char *label, ck_ad3_config c, int mask,
                     enum input input, enum layout layout, enum provider provider,
                     int fail_allocation, ck_ad3_status expected, ck_ad3_reason reason)
{
    const size_t cells = c.n * c.n * c.n, storage = cells * sizeof(double);
    double *canonical = malloc(storage), *buffer = malloc((cells + 1) * sizeof(double));
    double *scratch = malloc(storage);
    require(canonical && buffer && scratch, "fixture allocation failed", label, c.n, provider, mask);
    field(canonical, c.n, input);
    if (strcmp(label, "reject_nonfinite") == 0)
        canonical[0] = NAN;
    if (strcmp(label, "reject_magnitude") == 0)
        canonical[0] = DBL_MAX;
    memcpy(buffer, canonical, storage);
    buffer[cells] = 133.875;
    for (size_t i = 0; i < cells; ++i)
        scratch[i] = 133.875;
    double *out = layout == disjoint ? scratch : buffer + (layout == partial_alias);
    ck_ad3_stats stats = {0};
    size_t impulses = 0;
    ck_ad3_test_memory_reset((size_t)fail_allocation);
    ck_ad3_status status;
    if (provider == derived) {
        status = ck_ad3_public_full_solve_counted(&c, buffer, out, &stats, &impulses);
    } else {
        ck_ad3_policy policy = provider == direct ? CK_AD3_REPEAT :
                               provider == automatic ? CK_AD3_AUTO : CK_AD3_FOURIER;
        status = ck_ad3_solve(&c, policy, buffer, out, &stats);
    }
    size_t peak = ck_ad3_test_peak_bytes(), live = ck_ad3_test_live_bytes();
    size_t allocations = ck_ad3_test_allocations();
    require(status == expected, "status mismatch", label, c.n, provider, mask);
    require(live == 0 && peak <= 128 * cells + 65536, "workspace bound", label, c.n, provider, mask);
    if (layout == disjoint)
        require(!memcmp(canonical, buffer, storage), "input changed", label, c.n, provider, mask);
    if (status == CK_AD3_OK) {
        require(stats.steps == c.steps && stats.dt == c.dt && stats.reason == reason, "schedule or reason mismatch",
                label, c.n, provider, mask);
        if (stats.executed == CK_AD3_REPEAT) {
            require(stats.rhs_evaluations == 3 * c.steps && !stats.forward_ffts &&
                    !stats.inverse_ffts && !stats.powered_modes, "repeat work mismatch", label, c.n, provider, mask);
        } else {
            require(stats.executed == CK_AD3_FOURIER && stats.forward_ffts == 1 && stats.inverse_ffts == 1 &&
                    stats.powered_modes == cells && !stats.rhs_evaluations, "FFT work mismatch",
                    label, c.n, provider, mask);
        }
        require(impulses == (provider == derived ? 27 : 0), "public setup work mismatch",
                label, c.n, provider, mask);
        if (reason == CK_AD3_REASON_FFT_ALLOC)
            require(stats.executed == CK_AD3_REPEAT && allocations == 2, "allocation fallback count",
                    label, c.n, provider, mask);
        for (size_t i = 0; i < cells; ++i)
            require(isfinite(out[i]), "nonfinite result", label, c.n, provider, mask);
    } else {
        require(impulses == 0 && stats.steps == 0, "rejected call advanced", label, c.n, provider, mask);
        for (size_t i = 0; i < cells; ++i)
            require(out[i] == 133.875, "rejected call wrote output", label, c.n, provider, mask);
    }
    require(fwrite(canonical, sizeof(double), cells, bytes) == cells &&
            fwrite(out, sizeof(double), cells, bytes) == cells,
            "capture write failed", label, c.n, provider, mask);
    printf("%s\t%s\t%s\t%s\t%zu\t%zu\t%d\t%a\t%d\t%d\t%d\t%zu\t%zu\t%zu\t%zu\t%zu\t%zu\t%zu\t%zu\t%zu\n",
           label, providers[provider], layouts[layout], inputs[input], c.n, c.steps, mask, c.dt,
           status, stats.reason, stats.executed, stats.steps, stats.rhs_evaluations, stats.forward_ffts,
           stats.inverse_ffts, stats.powered_modes, impulses, peak, allocations, cells);
    free(scratch);
    free(buffer);
    free(canonical);
}

int main(int argc, char **argv)
{
    if (argc != 2)
        return 2;
    FILE *bytes = fopen(argv[1], "wb");
    if (!bytes)
        return 2;

    const size_t grid[] = {4, 5, 8, 9};
    for (size_t g = 0; g < sizeof(grid) / sizeof(grid[0]); ++g)
        for (int mask = 0; mask < 8; ++mask)
            for (int route = direct; route <= derived; ++route)
                for (int initial = impulse; initial <= random_signed; ++initial)
                    exercise(bytes, "cross_mask", config(grid[g], 3, mask), mask, initial,
                             disjoint, route, 0, CK_AD3_OK, CK_AD3_REASON_FORCED);
    for (int route = direct; route <= spectral; ++route)
        for (int alias = exact_alias; alias <= partial_alias; ++alias)
            exercise(bytes, "output_alias", config(8, 5, 7), 7, random_signed, alias,
                     route, 0, CK_AD3_OK, route == automatic ? CK_AD3_REASON_COST : CK_AD3_REASON_FORCED);
    for (int route = direct; route <= derived; ++route)
        for (int initial = signed_zero; initial <= subnormal; ++initial)
            exercise(bytes, "zero_and_subnormal", config(5, 2, 7), 7, initial, disjoint, route,
                     0, CK_AD3_OK, CK_AD3_REASON_FORCED);
    exercise(bytes, "non_power_two_auto", config(9, 48, 7), 7, random_signed, disjoint, automatic,
             0, CK_AD3_OK, CK_AD3_REASON_GRID);
    exercise(bytes, "non_power_two_forced", config(9, 48, 7), 7, random_signed, disjoint, spectral,
             0, CK_AD3_INELIGIBLE, CK_AD3_REASON_GRID);
    exercise(bytes, "auto_threshold", config(8, 36, 7), 7, random_signed, disjoint, automatic,
             0, CK_AD3_OK, CK_AD3_REASON_COST);
    exercise(bytes, "auto_threshold", config(8, 37, 7), 7, random_signed, disjoint, automatic,
             0, CK_AD3_OK, CK_AD3_REASON_AUTO_FOURIER);
    exercise(bytes, "fft_allocation_fallback", config(8, 48, 7), 7, random_signed, disjoint, automatic,
             1, CK_AD3_OK, CK_AD3_REASON_FFT_ALLOC);
    exercise(bytes, "fft_allocation_forced", config(8, 48, 7), 7, random_signed, disjoint, spectral,
             1, CK_AD3_ALLOC, CK_AD3_REASON_FORCED);
    ck_ad3_config bad = config(5, 1, 7);
    for (int route = direct; route <= derived; ++route) {
        exercise(bytes, "reject_nonfinite", bad, 7, random_signed, disjoint, route,
                 0, CK_AD3_NONFINITE, CK_AD3_REASON_NONE);
        exercise(bytes, "reject_magnitude", bad, 7, random_signed, disjoint, route,
                 0, CK_AD3_NONFINITE, CK_AD3_REASON_NONE);
        ck_ad3_config tensor = bad;
        tensor.D[0] = 0.0;
        exercise(bytes, "reject_tensor", tensor, 7, random_signed, disjoint, route,
                 0, CK_AD3_TENSOR, CK_AD3_REASON_NONE);
        ck_ad3_config steps = bad;
        steps.steps = ((size_t)1 << 24) + 1;
        exercise(bytes, "reject_steps", steps, 7, random_signed, disjoint, route,
                 0, CK_AD3_WORK_LIMIT, CK_AD3_REASON_NONE);
    }
    return fclose(bytes) == 0 ? 0 : 1;
}
