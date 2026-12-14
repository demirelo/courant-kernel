#include "ck_synth.h"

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

static ck_ad2_config uniform_config(size_t n, size_t batch, double *east, double *north,
                                    double vx, double vy, double final_time)
{
    for (size_t i = 0; i < n * n; ++i) {
        east[i] = vx;
        north[i] = vy;
    }
    return (ck_ad2_config){
        .n = n, .batch = batch, .diffusivity = 0x1p-6, .final_time = final_time,
        .divergence_tol = 0.0, .east = east, .north = north
    };
}

static void check_close(const double *input, const double *actual, const double *expected,
                        size_t count, size_t batch, double tolerance)
{
    for (size_t tracer = 0; tracer < batch; ++tracer) {
        double scale = 0.0;
        for (size_t i = tracer; i < count; i += batch) {
            scale = fmax(scale, fabs(input[i]));
        }
        for (size_t i = tracer; i < count; i += batch) {
            CHECK(isfinite(actual[i]));
            CHECK(fabs(actual[i] - expected[i]) <= tolerance * scale);
        }
    }
}

static void test_impulse_orientation(void)
{
    enum { n = 8, batch = 2, cells = n * n, count = cells * batch };
    double east[cells], north[cells], out[count];
    double input[count] = {1.0};
    for (int sign = -1; sign <= 1; sign += 2) {
        const ck_ad2_config config = uniform_config(n, batch, east, north,
                                                   sign * 0.125, -sign * 0.125, 0.125);
        ck_synth_plan *plan = NULL;
        CHECK(ck_synth_plan_create(&config, CK_SYNTH_FOURIER_ONLY, &plan) == CK_AD2_OK);
        ck_synth_info info = ck_synth_plan_info(plan);
        CHECK(info.eligible == 1 && info.selected == CK_SYNTH_FOURIER);
        CHECK(info.last_used == CK_SYNTH_NOT_RUN && info.ad2.steps == 1);
        CHECK(ck_synth_solve(plan, input, out) == CK_AD2_OK);
        info = ck_synth_plan_info(plan);
        CHECK(info.last_used == CK_SYNTH_FOURIER && info.reason == CK_SYNTH_REASON_NONE);

        double expected[count] = {0.0};
        expected[0] = 0.5;
        expected[batch] = 0.125 + sign * 0.0625;                 /* East */
        expected[(n - 1) * batch] = 0.125 - sign * 0.0625;       /* West */
        expected[n * batch] = 0.125 - sign * 0.0625;             /* North */
        expected[(n - 1) * n * batch] = 0.125 + sign * 0.0625;   /* South */
        check_close(input, out, expected, count, batch, 2e-15);
        ck_synth_plan_destroy(plan);
    }
}

static void test_nyquist_and_constant(void)
{
    enum { n = 8, batch = 2, cells = n * n, count = cells * batch };
    double east[cells], north[cells], input[count], out[count];
    for (size_t y = 0; y < n; ++y) {
        for (size_t x = 0; x < n; ++x) {
            const size_t cell = y * n + x;
            input[cell * batch] = (x + y) % 2 == 0 ? 1.0 : -1.0;
            input[cell * batch + 1] = -0.5;
        }
    }

    /* The checkerboard symbol is 1 - 8 mu. Exercise zero and both parities. */
    const double times[] = {0.25, 0.2, 0.4};
    const size_t steps[] = {2, 1, 2};
    const double gain[] = {0.0, -0.6, 0.36};
    for (size_t trial = 0; trial < sizeof(times) / sizeof(times[0]); ++trial) {
        const ck_ad2_config config = uniform_config(n, batch, east, north, 0.0, 0.0, times[trial]);
        ck_synth_plan *plan = NULL;
        CHECK(ck_synth_plan_create(&config, CK_SYNTH_FOURIER_ONLY, &plan) == CK_AD2_OK);
        CHECK(ck_synth_plan_info(plan).ad2.steps == steps[trial]);
        CHECK(ck_synth_solve(plan, input, out) == CK_AD2_OK);
        for (size_t i = 0; i < cells; ++i) {
            if (trial == 0) {
                CHECK(out[i * batch] == 0.0);
            }
            CHECK(fabs(out[i * batch] - gain[trial] * input[i * batch]) <= 2e-15);
            CHECK(fabs(out[i * batch + 1] + 0.5) <= 2e-15);
        }
        ck_synth_plan_destroy(plan);
    }
}

static void test_signed_batch_and_reuse(void)
{
    enum { n = 16, batch = 3, cells = n * n, count = cells * batch };
    double east[cells], north[cells], input[count], expected[count], out[count], in_place[count];
    const ck_ad2_config config = uniform_config(n, batch, east, north, -0.125, 0.1875, 16.0);
    ck_synth_plan *repeat = NULL;
    ck_synth_plan *power = NULL;
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_REPEAT_ONLY, &repeat) == CK_AD2_OK);
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_AUTO, &power) == CK_AD2_OK);
    const ck_synth_info repeat_info = ck_synth_plan_info(repeat);
    const ck_synth_info power_info = ck_synth_plan_info(power);
    CHECK(repeat_info.eligible == 1 && repeat_info.selected == CK_SYNTH_REPEATED);
    CHECK(repeat_info.reason == CK_SYNTH_REASON_FORCED_REPEAT);
    CHECK(repeat_info.ad2.steps == power_info.ad2.steps);
    CHECK(repeat_info.threshold == power_info.threshold);
    CHECK(power_info.ad2.steps > power_info.threshold);
    CHECK(power_info.selected == CK_SYNTH_FOURIER);

    for (size_t i = 0; i < cells; ++i) {
        east[i] = NAN;
        north[i] = NAN;
    }
    uint64_t state = UINT64_C(4251);
    for (size_t trial = 0; trial < 2; ++trial) {
        for (size_t i = 0; i < count; ++i) {
            state = state * UINT64_C(6364136223846793005) + UINT64_C(1);
            const double sample = ((double)(state >> 55) - 256.0) * 0x1p-8;
            input[i] = i % batch == 2 ? sample * 0x1p-200 : sample;
        }
        memcpy(in_place, input, sizeof(input));
        CHECK(ck_synth_solve(repeat, input, expected) == CK_AD2_OK);
        CHECK(ck_synth_solve(power, input, out) == CK_AD2_OK);
        CHECK(ck_synth_solve(power, in_place, in_place) == CK_AD2_OK);
        CHECK(ck_synth_plan_info(power).last_used == CK_SYNTH_FOURIER);
        CHECK(ck_synth_plan_info(repeat).last_used == CK_SYNTH_REPEATED);
        CHECK(memcmp(out, in_place, sizeof(out)) == 0);
        check_close(input, out, expected, count, batch, 2e-12);
    }
    ck_synth_plan_destroy(power);
    ck_synth_plan_destroy(repeat);
}

static void test_selection_and_invalid_input(void)
{
    enum { n = 8, cells = n * n };
    double east[cells], north[cells], input[cells] = {0.0}, out[cells] = {0.0};
    ck_ad2_config config = uniform_config(6, 1, east, north, 0.0, 0.0, 1.0);
    ck_synth_plan *plan = NULL;
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_AUTO, &plan) == CK_AD2_OK);
    ck_synth_info info = ck_synth_plan_info(plan);
    CHECK(info.selected == CK_SYNTH_REPEATED && info.reason == CK_SYNTH_REASON_GRID);
    CHECK(info.eligible == 0 && info.last_used == CK_SYNTH_NOT_RUN);
    CHECK(ck_synth_solve(plan, input, out) == CK_AD2_OK);
    CHECK(ck_synth_plan_info(plan).last_used == CK_SYNTH_REPEATED);
    ck_synth_plan_destroy(plan);
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_FOURIER_ONLY, &plan) == CK_AD2_INVALID);
    CHECK(plan == NULL);

    config = uniform_config(n, 1, east, north, 0.03125, 0.0, 9.0);
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_AUTO, &plan) == CK_AD2_OK);
    info = ck_synth_plan_info(plan);
    CHECK(info.eligible == 1 && info.selected == CK_SYNTH_REPEATED);
    CHECK(info.reason == CK_SYNTH_REASON_COST && info.ad2.steps == 40 && info.threshold == 40.0);
    ck_synth_plan_destroy(plan);

    /* Each row has zero discrete divergence. One differs by one bit. */
    for (size_t x = 0; x < n; ++x) {
        east[n + x] = nextafter(east[x], INFINITY);
    }
    config.final_time = 20.0;
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_AUTO, &plan) == CK_AD2_OK);
    info = ck_synth_plan_info(plan);
    CHECK(info.selected == CK_SYNTH_REPEATED && info.reason == CK_SYNTH_REASON_FACES);
    CHECK(info.eligible == 0 && info.ad2.steps > info.threshold);
    CHECK(ck_synth_solve(plan, input, out) == CK_AD2_OK);
    CHECK(ck_synth_plan_info(plan).last_used == CK_SYNTH_REPEATED);
    ck_synth_plan_destroy(plan);
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_FOURIER_ONLY, &plan) == CK_AD2_INVALID);
    CHECK(plan == NULL);

    CHECK(ck_synth_plan_create(NULL, CK_SYNTH_AUTO, &plan) == CK_AD2_INVALID && plan == NULL);
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_AUTO, NULL) == CK_AD2_INVALID);
    CHECK(ck_synth_plan_create(&config, (ck_synth_policy)17, &plan) == CK_AD2_INVALID);
    CHECK(ck_synth_solve(NULL, input, out) == CK_AD2_INVALID);
    CHECK(ck_synth_plan_info(NULL).selected == CK_SYNTH_NOT_RUN);
    ck_synth_plan_destroy(NULL);

    config = uniform_config(n, 1, east, north, 0.0, 0.0, 1.0);
    north[0] = NAN;
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_FOURIER_ONLY, &plan) == CK_AD2_NONFINITE);
    CHECK(plan == NULL);
    north[0] = 0.0;
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_FOURIER_ONLY, &plan) == CK_AD2_OK);
    CHECK(ck_synth_solve(plan, NULL, out) == CK_AD2_INVALID);
    CHECK(ck_synth_solve(plan, input, NULL) == CK_AD2_INVALID);
    input[0] = INFINITY;
    out[0] = 42.0;
    CHECK(ck_synth_solve(plan, input, out) == CK_AD2_NONFINITE);
    CHECK(ck_synth_plan_info(plan).last_used == CK_SYNTH_NOT_RUN && out[0] == 42.0);
    ck_synth_plan_destroy(plan);
}

static void test_arithmetic_fallback(void)
{
    enum { n = 8, cells = n * n };
    double east[cells], north[cells], input[cells], out[cells];
    const ck_ad2_config config = uniform_config(n, 1, east, north, 0.0, 0.0, 10.0);
    ck_synth_plan *power = NULL;
    ck_synth_plan *automatic = NULL;
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_FOURIER_ONLY, &power) == CK_AD2_OK);
    CHECK(ck_synth_plan_create(&config, CK_SYNTH_AUTO, &automatic) == CK_AD2_OK);
    CHECK(ck_synth_plan_info(automatic).selected == CK_SYNTH_FOURIER);
    for (size_t i = 0; i < cells; ++i) {
        input[i] = DBL_MAX / 16.0;
        out[i] = 42.0;
    }
    /* The forward transform overflows on finite input. */
    CHECK(ck_synth_solve(power, input, out) == CK_AD2_NONFINITE);
    CHECK(ck_synth_plan_info(power).last_used == CK_SYNTH_FOURIER);
    CHECK(ck_synth_plan_info(power).reason == CK_SYNTH_REASON_ARITHMETIC);
    for (size_t i = 0; i < cells; ++i) {
        CHECK(out[i] == 42.0);
    }
    CHECK(ck_synth_solve(automatic, input, out) == CK_AD2_OK);
    CHECK(ck_synth_plan_info(automatic).selected == CK_SYNTH_FOURIER);
    CHECK(ck_synth_plan_info(automatic).last_used == CK_SYNTH_REPEATED);
    CHECK(ck_synth_plan_info(automatic).reason == CK_SYNTH_REASON_ARITHMETIC);
    check_close(input, out, input, cells, 1, 2e-13);

    for (size_t i = 0; i < cells; ++i) {
        input[i] = 0.0;
    }
    CHECK(ck_synth_solve(automatic, input, out) == CK_AD2_OK);
    CHECK(ck_synth_plan_info(automatic).last_used == CK_SYNTH_FOURIER);
    CHECK(ck_synth_plan_info(automatic).reason == CK_SYNTH_REASON_NONE);
    check_close(input, out, input, cells, 1, 0.0);
    ck_synth_plan_destroy(automatic);
    ck_synth_plan_destroy(power);

    ck_ad2_config one_step = config;
    one_step.final_time = 0.125;
    CHECK(ck_synth_plan_create(&one_step, CK_SYNTH_FOURIER_ONLY, &power) == CK_AD2_OK);
    input[0] = DBL_MAX;
    /* This forward spectrum is finite. The unscaled inverse overflows. */
    CHECK(ck_synth_solve(power, input, out) == CK_AD2_NONFINITE);
    CHECK(ck_synth_plan_info(power).reason == CK_SYNTH_REASON_ARITHMETIC);
    CHECK(out[0] == 0.0);
    ck_synth_plan_destroy(power);
}

int main(void)
{
    test_impulse_orientation();
    test_nyquist_and_constant();
    test_signed_batch_and_reuse();
    test_selection_and_invalid_input();
    test_arithmetic_fallback();
    puts("AD2 synthesis tests passed.");
    return EXIT_SUCCESS;
}
