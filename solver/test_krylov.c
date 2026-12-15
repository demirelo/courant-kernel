#include "ck_krylov.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(condition)                                                       \
    do {                                                                       \
        if (!(condition)) {                                                    \
            fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition);      \
            exit(EXIT_FAILURE);                                                \
        }                                                                      \
    } while (0)

static ck_ad2_config shear(size_t n, size_t batch, double *east, double *north, double final_time)
{
    const double turn = 2.0 * acos(-1.0);
    for (size_t y = 0; y < n; ++y) {
        const double speed = 0.06 * sin(turn * ((double)y + 0.5) / (double)n);
        for (size_t x = 0; x < n; ++x) {
            east[y * n + x] = speed;
            north[y * n + x] = 0.0;
        }
    }
    return (ck_ad2_config){
        .n = n, .batch = batch, .diffusivity = 0.002, .final_time = final_time,
        .divergence_tol = 0.0, .east = east, .north = north
    };
}

static double tracer_gap(const double *actual, const double *expected, size_t cells,
                         size_t batch, size_t tracer)
{
    double gap = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        const size_t j = i * batch + tracer;
        CHECK(isfinite(actual[j]));
        gap = fmax(gap, fabs(actual[j] - expected[j]));
    }
    return gap;
}

static double tracer_mean(const double *field, size_t cells, size_t batch, size_t tracer)
{
    double mean = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        mean += field[i * batch + tracer] / (double)cells;
    }
    return mean;
}

static void test_mixed_batch_and_rough_control(void)
{
    enum { n = 32, batch = 3, cells = n * n, count = cells * batch };
    double east[cells], north[cells], input[count], expected[count], actual[count], alias[count];
    const ck_ad2_config config = shear(n, batch, east, north, 1.0);
    const ck_krylov_options options = {.tolerance = 0.001, .max_degree = 2};
    const double turn = 2.0 * acos(-1.0);
    uint64_t random = UINT64_C(51731);
    for (size_t i = 0; i < cells; ++i) {
        const double y = ((double)(i / n) + 0.5) / n;
        random = random * UINT64_C(6364136223846793005) + UINT64_C(1);
        input[i * batch] = 0.25 + sin(turn * y);
        input[i * batch + 1] = ((double)(random >> 54) - 512.0) * 0x1p-9;
        input[i * batch + 2] = 0.0;
    }
    ck_ad2_plan *repeat = NULL;
    ck_krylov_plan *krylov = NULL;
    CHECK(ck_ad2_plan_create(&config, &repeat) == CK_AD2_OK);
    CHECK(ck_krylov_plan_create(&config, &options, &krylov) == CK_AD2_OK);
    CHECK(ck_krylov_plan_tracer_info(krylov, 0).last_used == CK_KRYLOV_NOT_RUN);
    CHECK(ck_ad2_solve(repeat, input, expected) == CK_AD2_OK);
    CHECK(ck_krylov_solve(krylov, input, actual) == CK_AD2_OK);
    const ck_krylov_info info = ck_krylov_plan_info(krylov);
    CHECK(info.rho >= 1.0 && info.rho < 1.0 + 1e-13);
    CHECK(info.ad2.steps == 10 && info.degree == 2);
    CHECK(info.arnoldi_tracers == 2 && info.fallback_tracers == 1);
    const ck_krylov_tracer_info smooth = ck_krylov_plan_tracer_info(krylov, 0);
    CHECK(smooth.last_used == CK_KRYLOV_ARNOLDI && smooth.degree == 1);
    CHECK(tracer_gap(actual, expected, cells, batch, 0) <= smooth.estimated_error);
    CHECK(smooth.estimated_error <= options.tolerance);
    CHECK(fabs(tracer_mean(actual, cells, batch, 0) - tracer_mean(input, cells, batch, 0)) < 2e-14);
    const ck_krylov_tracer_info rough = ck_krylov_plan_tracer_info(krylov, 1);
    CHECK(rough.last_used == CK_KRYLOV_REPEATED && rough.degree == 2);
    CHECK(rough.estimated_error > options.tolerance && rough.estimated_error < DBL_MAX);
    CHECK(tracer_gap(actual, expected, cells, batch, 1) == 0.0);
    const ck_krylov_tracer_info zero = ck_krylov_plan_tracer_info(krylov, 2);
    CHECK(zero.last_used == CK_KRYLOV_ARNOLDI && zero.estimated_error == 0.0 && zero.degree == 0);
    CHECK(tracer_gap(actual, expected, cells, batch, 2) == 0.0);
    CHECK(info.estimated_error == rough.estimated_error);

    memcpy(alias, input, sizeof(input));
    CHECK(ck_krylov_solve(krylov, alias, alias) == CK_AD2_OK);
    CHECK(memcmp(actual, alias, sizeof(actual)) == 0);
    ck_krylov_plan_destroy(krylov);
    ck_ad2_plan_destroy(repeat);
}

static void test_advection_couples_modes(void)
{
    enum { n = 32, cells = n * n };
    double east[cells], north[cells], input[cells], expected[cells], actual[cells];
    const ck_ad2_config config = shear(n, 1, east, north, 3.0);
    const ck_krylov_options options = {.tolerance = 0.001, .max_degree = 32};
    const double turn = 2.0 * acos(-1.0);
    for (size_t y = 0; y < n; ++y) {
        for (size_t x = 0; x < n; ++x) {
            const double phase = turn * (2.0 * (double)x - (double)y) / n;
            input[y * n + x] = 0.5 + 0.25 * cos(phase);
        }
    }
    ck_ad2_plan *repeat = NULL;
    ck_krylov_plan *krylov = NULL;
    CHECK(ck_ad2_plan_create(&config, &repeat) == CK_AD2_OK);
    CHECK(ck_krylov_plan_create(&config, &options, &krylov) == CK_AD2_OK);
    CHECK(ck_ad2_solve(repeat, input, expected) == CK_AD2_OK);
    CHECK(ck_krylov_solve(krylov, input, actual) == CK_AD2_OK);
    CHECK(tracer_gap(actual, input, cells, 1, 0) > 0.05);
    const ck_krylov_tracer_info info = ck_krylov_plan_tracer_info(krylov, 0);
    CHECK(info.last_used == CK_KRYLOV_ARNOLDI && info.degree > 2);
    CHECK(tracer_gap(actual, expected, cells, 1, 0) <= info.estimated_error);
    CHECK(info.estimated_error <= options.tolerance);
    CHECK(fabs(tracer_mean(actual, cells, 1, 0) - tracer_mean(input, cells, 1, 0)) < 2e-14);
    ck_krylov_plan_destroy(krylov);
    ck_ad2_plan_destroy(repeat);
}

static void test_constant_defect(void)
{
    enum { n = 16, cells = n * n };
    double east[cells], north[cells], input[cells], expected[cells], actual[cells];
    ck_ad2_config config = shear(n, 1, east, north, 1.0);
    for (size_t i = 0; i < cells; ++i) {
        east[i] = 0.03125;
        input[i] = -0.75;
    }
    east[0] += 0x1p-53;
    config.divergence_tol = 1e-11;
    ck_ad2_plan *repeat = NULL;
    ck_krylov_plan *krylov = NULL;
    CHECK(ck_ad2_plan_create(&config, &repeat) == CK_AD2_OK);
    CHECK(ck_ad2_solve(repeat, input, expected) == CK_AD2_OK);
    ck_krylov_options options = {.tolerance = 1e-3, .max_degree = 4};
    CHECK(ck_krylov_plan_create(&config, &options, &krylov) == CK_AD2_OK);
    CHECK(ck_krylov_solve(krylov, input, actual) == CK_AD2_OK);
    const ck_krylov_tracer_info estimate = ck_krylov_plan_tracer_info(krylov, 0);
    CHECK(estimate.last_used == CK_KRYLOV_ARNOLDI && estimate.degree == 0);
    CHECK(estimate.estimated_error > 0.0 && estimate.estimated_error <= options.tolerance);
    CHECK(tracer_gap(actual, expected, cells, 1, 0) <= estimate.estimated_error);
    ck_krylov_plan_destroy(krylov);
    options.tolerance = 0.0;
    CHECK(ck_krylov_plan_create(&config, &options, &krylov) == CK_AD2_OK);
    CHECK(ck_krylov_solve(krylov, input, actual) == CK_AD2_OK);
    CHECK(ck_krylov_plan_tracer_info(krylov, 0).last_used == CK_KRYLOV_REPEATED);
    CHECK(tracer_gap(actual, expected, cells, 1, 0) == 0.0);
    ck_krylov_plan_destroy(krylov);
    ck_ad2_plan_destroy(repeat);
}

static void test_invalid_and_unsafe(void)
{
    enum { n = 8, cells = n * n };
    double east[cells], north[cells], input[cells], expected[cells], out[cells];
    ck_ad2_config config = shear(n, 1, east, north, 1.0);
    config.diffusivity = 0.01;
    ck_krylov_options options = {.tolerance = 0.001, .max_degree = 4};
    ck_krylov_plan *plan = NULL;
    CHECK(ck_krylov_plan_create(&config, &options, NULL) == CK_AD2_INVALID);
    CHECK(ck_krylov_plan_create(NULL, &options, &plan) == CK_AD2_INVALID && plan == NULL);
    options.max_degree = 0;
    CHECK(ck_krylov_plan_create(&config, &options, &plan) == CK_AD2_INVALID && plan == NULL);
    options.max_degree = 65;
    CHECK(ck_krylov_plan_create(&config, &options, &plan) == CK_AD2_INVALID && plan == NULL);
    options.max_degree = 4;
    options.tolerance = NAN;
    CHECK(ck_krylov_plan_create(&config, &options, &plan) == CK_AD2_NONFINITE && plan == NULL);
    options.tolerance = -1.0;
    CHECK(ck_krylov_plan_create(&config, &options, &plan) == CK_AD2_INVALID && plan == NULL);
    options.tolerance = 0.001;
    config.diffusivity = 0.002; /* Some off-diagonal weights are negative. */
    CHECK(ck_krylov_plan_create(&config, &options, &plan) == CK_AD2_PE && plan == NULL);
    config.diffusivity = 0.01;
    CHECK(ck_krylov_plan_create(&config, &options, &plan) == CK_AD2_OK);
    CHECK(ck_krylov_solve(plan, NULL, out) == CK_AD2_INVALID);
    CHECK(ck_krylov_solve(plan, input, NULL) == CK_AD2_INVALID);
    for (size_t i = 0; i < cells; ++i) {
        input[i] = DBL_MAX / 2.0;
        out[i] = -3.0;
    }
    input[0] = INFINITY;
    CHECK(ck_krylov_solve(plan, input, out) == CK_AD2_NONFINITE && out[0] == -3.0);
    CHECK(ck_krylov_plan_tracer_info(plan, 0).last_used == CK_KRYLOV_NOT_RUN);
    for (size_t i = 0; i < cells; ++i) {
        input[i] = i % 2 == 0 ? DBL_MAX / 2.0 : -DBL_MAX / 2.0;
    }
    ck_ad2_plan *repeat = NULL;
    CHECK(ck_ad2_plan_create(&config, &repeat) == CK_AD2_OK);
    CHECK(ck_ad2_solve(repeat, input, expected) == CK_AD2_OK);
    CHECK(ck_krylov_solve(plan, input, out) == CK_AD2_OK);
    const ck_krylov_tracer_info info = ck_krylov_plan_tracer_info(plan, 0);
    CHECK(info.last_used == CK_KRYLOV_REPEATED && info.estimated_error == DBL_MAX);
    CHECK(tracer_gap(out, expected, cells, 1, 0) == 0.0);
    ck_ad2_plan_destroy(repeat);
    ck_krylov_plan_destroy(plan);
}

int main(void)
{
    test_mixed_batch_and_rough_control();
    test_advection_couples_modes();
    test_constant_defect();
    test_invalid_and_unsafe();
    puts("AD2 Krylov tests passed.");
    return EXIT_SUCCESS;
}
