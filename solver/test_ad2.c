#include "ck_ad2.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(condition)                                                            \
    do {                                                                            \
        if (!(condition)) {                                                         \
            fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition);           \
            exit(EXIT_FAILURE);                                                     \
        }                                                                           \
    } while (0)

static size_t field_index(size_t n, size_t batch, size_t x, size_t y, size_t tracer)
{
    return ((y * n + x) * batch) + tracer;
}

static int stream_value(size_t x, size_t y)
{
    return (int)((7 * x + 11 * y + 3 * x * y) % 13) - 6;
}

static void curl_velocity(size_t n, double *east, double *north)
{
    for (size_t y = 0; y < n; ++y) {
        for (size_t x = 0; x < n; ++x) {
            const size_t ex = (x + 1) % n;
            const size_t ny = (y + 1) % n;
            const int corner = stream_value(ex, ny);
            east[y * n + x] = 0x1p-5 + (corner - stream_value(ex, y)) * 0x1p-7;
            north[y * n + x] = -0x1p-6 + (stream_value(x, ny) - corner) * 0x1p-7;
        }
    }
}

static double reference_flux(double speed, double diffusion_per_width, double left, double right)
{
    return speed * ((left + right) / 2.0) - diffusion_per_width * (right - left);
}

static void test_one_step_reference(void)
{
    enum { n = 5, batch = 3 };
    double east[n * n], north[n * n], initial[n * n * batch], out[n * n * batch];
    curl_velocity(n, east, north);
    for (size_t y = 0; y < n; ++y) {
        for (size_t x = 0; x < n; ++x) {
            for (size_t b = 0; b < batch; ++b) {
                initial[field_index(n, batch, x, y, b)] =
                    (double)(x * x + y * b) - (double)(2 * y + b);
            }
        }
    }
    const ck_ad2_config config = {
        .n = n, .batch = batch, .diffusivity = 0x1p-5, .final_time = 0x1p-6,
        .divergence_tol = 0.0, .east = east, .north = north
    };
    ck_ad2_plan *plan = NULL;
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_OK);
    const ck_ad2_info info = ck_ad2_plan_info(plan);
    CHECK(info.steps == 1 && info.dt == config.final_time && info.max_abs_divergence == 0.0);
    CHECK(ck_ad2_solve(plan, initial, out) == CK_AD2_OK);
    for (size_t y = 0; y < n; ++y) {
        const size_t south_y = (y + n - 1) % n;
        const size_t north_y = (y + 1) % n;
        for (size_t x = 0; x < n; ++x) {
            const size_t west_x = (x + n - 1) % n;
            const size_t east_x = (x + 1) % n;
            for (size_t b = 0; b < batch; ++b) {
                const size_t i = field_index(n, batch, x, y, b);
                const double center = initial[i];
                const double d = config.diffusivity * n;
                const double e = reference_flux(east[y * n + x], d, center,
                    initial[field_index(n, batch, east_x, y, b)]);
                const double w = reference_flux(east[y * n + west_x], d,
                    initial[field_index(n, batch, west_x, y, b)], center);
                const double up = reference_flux(north[y * n + x], d, center,
                    initial[field_index(n, batch, x, north_y, b)]);
                const double down = reference_flux(north[south_y * n + x], d,
                    initial[field_index(n, batch, x, south_y, b)], center);
                const double expected = center - info.dt * n * ((e - w) + (up - down));
                CHECK(fabs(out[i] - expected) <= 1e-13);
            }
        }
    }
    ck_ad2_plan_destroy(plan);
}

static void test_mass_range_constants_and_reuse(void)
{
    enum { n = 7, batch = 5, count = n * n * batch };
    double east[n * n], north[n * n], initial[count], out[count], in_place[count];
    curl_velocity(n, east, north);
    for (size_t cell = 0; cell < n * n; ++cell) {
        for (size_t b = 0; b < batch; ++b) {
            initial[cell * batch + b] =
                b == 0 ? -0.375 : (double)(((b + 2) * cell) % 29) / 32.0;
        }
    }
    memcpy(in_place, initial, sizeof(in_place));
    const ck_ad2_config config = {
        .n = n, .batch = batch, .diffusivity = 0.05, .final_time = 2.0,
        .divergence_tol = 0.0, .east = east, .north = north
    };
    ck_ad2_plan *plan = NULL;
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_OK);
    CHECK(ck_ad2_plan_info(plan).steps == 22);

    /* The workspace has its own weights. It does not read the input faces again. */
    for (size_t cell = 0; cell < n * n; ++cell) {
        east[cell] = NAN;
        north[cell] = NAN;
    }
    CHECK(ck_ad2_solve(plan, initial, out) == CK_AD2_OK);
    CHECK(ck_ad2_solve(plan, in_place, in_place) == CK_AD2_OK);
    for (size_t i = 0; i < count; ++i) {
        CHECK(out[i] == in_place[i]);
    }
    for (size_t b = 0; b < batch; ++b) {
        double initial_mass = 0.0;
        double final_mass = 0.0;
        for (size_t cell = 0; cell < n * n; ++cell) {
            const size_t i = cell * batch + b;
            initial_mass += initial[i];
            final_mass += out[i];
            if (b == 0) {
                CHECK(fabs(out[i] - initial[i]) <= 3e-15);
            } else {
                CHECK(0.0 <= out[i] && out[i] <= 0.875 + 3e-15);
            }
        }
        CHECK(fabs(initial_mass - final_mass) <= 1e-12);
    }
    ck_ad2_plan_destroy(plan);
}

static void test_impulse_at_peclet_limit(void)
{
    enum { n = 4 };
    double east[n * n], north[n * n], initial[n * n] = {1.0}, out[n * n];
    const ck_ad2_config config = {
        .n = n, .batch = 1, .diffusivity = 0x1p-4, .final_time = 0x1p-3,
        .divergence_tol = 0.0, .east = east, .north = north
    };
    for (size_t i = 0; i < n * n; ++i) {
        east[i] = 0.5;
        north[i] = -0.5;
    }
    ck_ad2_plan *plan = NULL;
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_OK);
    CHECK(ck_ad2_plan_info(plan).max_peclet == 2.0);
    CHECK(ck_ad2_solve(plan, initial, out) == CK_AD2_OK);
    for (size_t i = 0; i < n * n; ++i) {
        const double expected = i == 0 ? 0.5 : (i == 1 || i == 12 ? 0.25 : 0.0);
        CHECK(out[i] == expected);
    }
    ck_ad2_plan_destroy(plan);

    for (size_t i = 0; i < n * n; ++i) {
        east[i] = 0.0;
        north[i] = 0.0;
    }
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_OK);
    CHECK(ck_ad2_plan_info(plan).max_peclet == 0.0);
    CHECK(ck_ad2_solve(plan, initial, out) == CK_AD2_OK);
    for (size_t i = 0; i < n * n; ++i) {
        const double expected = i == 0 ? 0.5 :
            (i == 1 || i == 3 || i == 4 || i == 12 ? 0.125 : 0.0);
        CHECK(out[i] == expected);
    }
    ck_ad2_plan_destroy(plan);
}

static void test_divergence_residual(void)
{
    enum { n = 3 };
    double east[n * n];
    double north[n * n] = {0.0};
    double initial[n * n], out[n * n];
    for (size_t i = 0; i < n * n; ++i) {
        east[i] = 1.0;
    }
    east[0] += 0x1p-46;
    ck_ad2_config config = {
        .n = n, .batch = 1, .diffusivity = 1.0, .final_time = 0x1p-6,
        .divergence_tol = 0.0, .east = east, .north = north
    };
    ck_ad2_plan *plan = NULL;
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_DIVERGENCE);
    CHECK(plan == NULL);

    const double divergence = n * (east[0] - east[1]);
    config.divergence_tol = divergence;
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_OK);
    const ck_ad2_info info = ck_ad2_plan_info(plan);
    CHECK(info.max_abs_divergence == divergence);
    for (size_t i = 0; i < n * n; ++i) {
        initial[i] = 1.0;
    }
    CHECK(ck_ad2_solve(plan, initial, out) == CK_AD2_OK);
    double final_mass = 0.0;
    for (size_t i = 0; i < n * n; ++i) {
        final_mass += out[i];
    }
    CHECK(final_mass == n * n);
    CHECK(out[0] == 1.0 - info.dt * divergence);
    CHECK(out[1] == 1.0 + info.dt * divergence);

    for (size_t i = 0; i < n * n; ++i) {
        initial[i] = DBL_MAX;
        out[i] = 42.0;
    }
    CHECK(ck_ad2_solve(plan, initial, out) == CK_AD2_NONFINITE);
    for (size_t i = 0; i < n * n; ++i) {
        CHECK(out[i] == 42.0);
    }
    ck_ad2_plan_destroy(plan);
}

static void test_scale_aware_divergence(void)
{
    enum { small = 4, large = 8 };
    double east[large * large] = {1e-12};
    double north[large * large] = {0.0};
    ck_ad2_config config = {
        .n = small, .batch = 1, .diffusivity = 1e-12, .final_time = 1.0,
        .divergence_tol = 1e-11, .east = east, .north = north
    };
    ck_ad2_plan *plan = NULL;
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_DIVERGENCE && plan == NULL);
    east[0] = 0.0;
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_OK);
    CHECK(ck_ad2_plan_info(plan).max_abs_divergence == 0.0);
    ck_ad2_plan_destroy(plan);

    /* A fast, divergence-free row must not relax the limit of a distant cell. */
    config.diffusivity = 1.0;
    for (size_t x = 0; x < small; ++x) {
        east[(small - 1) * small + x] = 0.5;
    }
    east[0] = 1e-16;
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_DIVERGENCE && plan == NULL);
    east[0] = 0.0;
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_OK);
    ck_ad2_plan_destroy(plan);

    const double angle = 2.0 * acos(-1.0) / large;
    double psi[large * large];
    for (size_t y = 0; y < large; ++y) {
        for (size_t x = 0; x < large; ++x) {
            psi[y * large + x] = sin(angle * (double)x + 0.17) *
                                 cos(angle * (double)y - 0.19);
        }
    }
    for (size_t y = 0; y < large; ++y) {
        const size_t up = (y + 1) % large;
        for (size_t x = 0; x < large; ++x) {
            const size_t right = (x + 1) % large;
            const size_t i = y * large + x;
            const double corner = psi[up * large + right];
            east[i] = 1e100 * (corner - psi[y * large + right]);
            north[i] = 1e100 * (psi[up * large + x] - corner);
        }
    }
    config.n = large;
    config.diffusivity = 1e100;
    config.final_time = 1e-102;
    config.divergence_tol = 1e99;
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_OK);
    double max_divergence = 0.0;
    for (size_t y = 0; y < large; ++y) {
        for (size_t x = 0; x < large; ++x) {
            const size_t i = y * large + x;
            const double left = east[y * large + (x + large - 1) % large];
            const double down = north[((y + large - 1) % large) * large + x];
            const double divergence = large * fabs((east[i] - left) + (north[i] - down));
            const double local_speed = fmax(fmax(fabs(east[i]), fabs(left)),
                                             fmax(fabs(north[i]), fabs(down)));
            CHECK(divergence <= 64.0 * DBL_EPSILON * large * local_speed);
            max_divergence = fmax(max_divergence, divergence);
        }
    }
    CHECK(ck_ad2_plan_info(plan).max_abs_divergence == max_divergence);
    ck_ad2_plan_destroy(plan);
}

static void test_bad_arguments(void)
{
    enum { n = 3 };
    double east[n * n] = {0.0}, north[n * n] = {0.0};
    double initial[n * n] = {NAN}, out[n * n] = {42.0};
    ck_ad2_config good = {
        .n = n, .batch = 1, .diffusivity = 0.125, .final_time = 0.25,
        .divergence_tol = 0.0, .east = east, .north = north
    };
    ck_ad2_plan *plan = NULL;
    CHECK(ck_ad2_plan_create(NULL, &plan) == CK_AD2_INVALID && plan == NULL);
    CHECK(ck_ad2_plan_create(&good, NULL) == CK_AD2_INVALID);
    CHECK(ck_ad2_solve(NULL, initial, out) == CK_AD2_INVALID);
    CHECK(ck_ad2_plan_info(NULL).steps == 0);
    ck_ad2_plan_destroy(NULL);

    ck_ad2_config bad = good;
    bad.n = 2;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_INVALID && plan == NULL);
    bad.n = SIZE_MAX;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_INVALID && plan == NULL);
    bad = good;
    bad.batch = 0;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_INVALID && plan == NULL);
    bad.batch = SIZE_MAX;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_INVALID && plan == NULL);
    bad = good;
    bad.east = NULL;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_INVALID && plan == NULL);
    bad = good;
    bad.diffusivity = 0.0;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_INVALID && plan == NULL);
    bad.diffusivity = INFINITY;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_NONFINITE && plan == NULL);
    bad = good;
    bad.final_time = 0.0;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_INVALID && plan == NULL);
    bad.final_time = 1e30;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_INVALID && plan == NULL);
    bad.final_time = DBL_MAX;
    bad.diffusivity = 1.0;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_NONFINITE && plan == NULL);
    bad.final_time = DBL_TRUE_MIN;
    bad.diffusivity = DBL_TRUE_MIN;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_INVALID && plan == NULL);
    bad = good;
    bad.divergence_tol = -1.0;
    CHECK(ck_ad2_plan_create(&bad, &plan) == CK_AD2_INVALID && plan == NULL);

    east[0] = NAN;
    CHECK(ck_ad2_plan_create(&good, &plan) == CK_AD2_NONFINITE && plan == NULL);
    east[0] = nextafter(2.0 * good.diffusivity * n, INFINITY);
    CHECK(ck_ad2_plan_create(&good, &plan) == CK_AD2_PE && plan == NULL);
    east[0] = 0.0;
    CHECK(ck_ad2_plan_create(&good, &plan) == CK_AD2_OK);
    CHECK(ck_ad2_solve(plan, initial, NULL) == CK_AD2_INVALID);
    CHECK(ck_ad2_solve(plan, NULL, out) == CK_AD2_INVALID);
    CHECK(ck_ad2_solve(plan, initial, out) == CK_AD2_NONFINITE);
    CHECK(out[0] == 42.0);
    ck_ad2_plan_destroy(plan);
}

static double fourier_error(size_t n)
{
    const size_t cells = n * n;
    double *east = malloc(cells * sizeof(double));
    double *north = malloc(cells * sizeof(double));
    double *initial = malloc(cells * sizeof(double));
    double *out = malloc(cells * sizeof(double));
    CHECK(east != NULL && north != NULL && initial != NULL && out != NULL);
    const double ax = 0.125;
    const double ay = -0.0625;
    const double pi = acos(-1.0);
    const double kx = 4.0 * pi;
    const double ky = -2.0 * pi;
    const double frac_x = kx / (2.0 * (double)n);
    const double frac_y = ky / (2.0 * (double)n);
    const double amplitude = 0.25 * (sin(frac_x) / frac_x) * (sin(frac_y) / frac_y);
    const ck_ad2_config config = {
        .n = n, .batch = 1, .diffusivity = 0x1p-6, .final_time = 0.225,
        .divergence_tol = 0.0, .east = east, .north = north
    };
    for (size_t y = 0; y < n; ++y) {
        for (size_t x = 0; x < n; ++x) {
            const size_t i = y * n + x;
            east[i] = ax;
            north[i] = ay;
            const double phase = kx * ((double)x + 0.5) / (double)n +
                                 ky * ((double)y + 0.5) / (double)n + 0.123;
            initial[i] = 0.5 + amplitude * cos(phase);
        }
    }
    ck_ad2_plan *plan = NULL;
    CHECK(ck_ad2_plan_create(&config, &plan) == CK_AD2_OK);
    /* Keep dt divided by h squared fixed as the grid is refined. */
    CHECK(ck_ad2_plan_info(plan).steps == n * n / 64);
    CHECK(ck_ad2_solve(plan, initial, out) == CK_AD2_OK);
    const double attenuation = exp(-config.diffusivity * config.final_time * (kx * kx + ky * ky));
    const double shift = config.final_time * (kx * ax + ky * ay);
    double max_error = 0.0;
    for (size_t y = 0; y < n; ++y) {
        for (size_t x = 0; x < n; ++x) {
            const double phase = kx * ((double)x + 0.5) / (double)n +
                                 ky * ((double)y + 0.5) / (double)n + 0.123 - shift;
            const double expected = 0.5 + amplitude * attenuation * cos(phase);
            max_error = fmax(max_error, fabs(out[y * n + x] - expected));
        }
    }
    ck_ad2_plan_destroy(plan);
    free(out);
    free(initial);
    free(north);
    free(east);
    return max_error;
}

int main(void)
{
    test_one_step_reference();
    test_mass_range_constants_and_reuse();
    test_impulse_at_peclet_limit();
    test_divergence_residual();
    test_scale_aware_divergence();
    test_bad_arguments();
    const double coarse = fourier_error(16);
    const double medium = fourier_error(32);
    const double fine = fourier_error(64);
    CHECK(medium < coarse / 3.0);
    CHECK(fine < medium / 3.0);
    printf("AD2 tests passed. Fourier max errors for N=16,32,64: %.9g %.9g %.9g\n",
           coarse, medium, fine);
    return EXIT_SUCCESS;
}
