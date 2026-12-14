/* Compile this file on its own to test the private weight builder. */
#include "ck_cheb.c"

#include <stdio.h>

#define CHECK(condition)                                                            \
    do {                                                                            \
        if (!(condition)) {                                                         \
            fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition);           \
            exit(EXIT_FAILURE);                                                     \
        }                                                                           \
    } while (0)

static ck_ad2_config sized_config(size_t n, size_t batch, size_t steps,
                                 const double *east, const double *north)
{
    const double diffusivity = 0.002;
    const double end_time = 0.9 * ((double)steps - 0.25) /
                            (4.0 * diffusivity * (double)n * (double)n);
    return (ck_ad2_config){n, batch, diffusivity, end_time, 1e-11, east, north};
}

static double gap(const double *a, const double *b, size_t cells, size_t batch, size_t tracer)
{
    double largest = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        const size_t index = i * batch + tracer;
        CHECK(isfinite(a[index]) && isfinite(b[index]));
        largest = fmax(largest, fabs(a[index] - b[index]));
    }
    return largest;
}

static double mean_gap(const double *a, const double *b, size_t cells, size_t batch, size_t tracer)
{
    double difference = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        const size_t index = i * batch + tracer;
        difference += a[index] - b[index];
    }
    return fabs(difference) / (double)cells;
}

struct observed_basis {
    size_t cells;
    size_t batch;
    size_t count;
};

static void check_observed(size_t tracer, size_t degree, const double *vector, size_t cells,
                           void *context)
{
    struct observed_basis *observed = context;
    CHECK(observed->cells == cells && tracer < observed->batch);
    CHECK(observed->count == 58 * tracer + degree);
    CHECK(all_finite(vector, cells));
    ++observed->count;
}

static void test_variable_flow_and_export(void)
{
    enum { n = 128, batch = 2, cells = n * n, count = cells * batch };
    double *fields = malloc((2 * cells + 4 * count) * sizeof(double));
    CHECK(fields != NULL);
    double *east = fields;
    double *north = east + cells;
    double *input = north + cells;
    double *repeat = input + count;
    double *actual = repeat + count;
    double *observed = actual + count;
    const double turn = 2.0 * acos(-1.0);
    for (size_t y = 0; y < n; ++y) {
        const double speed = 0.06 * sin(turn * ((double)y + 0.5) / n);
        for (size_t x = 0; x < n; ++x) {
            const size_t cell = y * n + x;
            east[cell] = speed;
            north[cell] = 0.0;
            input[batch * cell] = 0.5 + 0.25 * cos(turn * (2.0 * (double)x - (double)y) / n);
            input[batch * cell + 1] = -0.75;
        }
    }
    const ck_ad2_config config = {n, batch, 0.002, 1.0, 0.0, east, north};
    ck_cheb_plan *plan = NULL;
    CHECK(ck_cheb_plan_create(&config, NULL, &plan) == CK_AD2_OK);
    CHECK(ck_cheb_plan_tracer_info(plan, 0).last_used == CK_CHEB_NOT_RUN);
    CHECK(ck_cheb_solve(plan, input, actual) == CK_AD2_OK);
    const ck_cheb_info info = ck_cheb_plan_info(plan);
    CHECK(info.ad2.steps == 146 && info.degree == 56);
    CHECK(info.chebyshev_tracers == batch && info.fallback_tracers == 0);
    CHECK(info.rho >= 1.0 && info.rho < 1.0 + 1e-13);
    CHECK(fabs(info.escape_weight - 3.5409335e-6) < 1e-12);
    CHECK(ck_ad2_solve(plan->ad2, input, repeat) == CK_AD2_OK);
    for (size_t b = 0; b < batch; ++b) {
        const ck_cheb_tracer_info report = ck_cheb_plan_tracer_info(plan, b);
        CHECK(report.last_used == CK_CHEB_CHEBYSHEV && report.reason == CK_CHEB_REASON_NONE);
        CHECK(report.degree == 56 && report.estimated_error <= 0.001);
        CHECK(report.boundary_norm <= report.boundary_ceiling);
        CHECK(report.boundary_ceiling > 282.0 && report.boundary_ceiling < 283.0);
        CHECK(gap(actual, repeat, cells, batch, b) <= report.estimated_error);
        CHECK(mean_gap(input, actual, cells, batch, b) < 1e-10);
    }
    CHECK(gap(actual, input, cells, batch, 0) > 0.01);
    CHECK(gap(actual, input, cells, batch, 1) == 0.0);
    struct observed_basis trace = {cells, batch, 0};
    memcpy(observed, input, count * sizeof(double));
    CHECK(ck_cheb_solve_observed(plan, observed, observed, check_observed, &trace) == CK_AD2_OK);
    CHECK(trace.count == 58 * batch);
    CHECK(memcmp(actual, observed, count * sizeof(double)) == 0);
    observed[0] = 73.0;
    input[0] = NAN;
    CHECK(ck_cheb_solve(plan, input, observed) == CK_AD2_NONFINITE);
    CHECK(observed[0] == 73.0);
    CHECK(ck_cheb_plan_tracer_info(plan, 0).last_used == CK_CHEB_NOT_RUN);
    ck_cheb_plan_destroy(plan);
    free(fields);
}

static struct cell_weights shift_row(double d, double width, double dt, double mu,
                                     double east, double west, double north, double south)
{
    (void)d;
    (void)width;
    (void)dt;
    (void)mu;
    (void)east;
    (void)west;
    (void)north;
    (void)south;
    return (struct cell_weights){.east = 1.0};
}

static struct cell_weights negative_row(double d, double width, double dt, double mu,
                                        double east, double west, double north, double south)
{
    struct cell_weights w = shift_row(d, width, dt, mu, east, west, north, south);
    w.east = -w.east;
    return w;
}

static void test_cyclic_shift_controls(void)
{
    enum { n = 4, batch = 3, cells = n * n };
    const double faces[cells] = {0.0};
    const double pattern[n] = {1.0, 0.0, -1.0, 0.0};
    double in[cells * batch], out[cells * batch], repeat[cells * batch];
    for (size_t i = 0; i < cells; ++i) {
        in[batch * i] = pattern[i % n];
        in[batch * i + 1] = (0.75 * DBL_MAX) * pattern[i % n];
        in[batch * i + 2] = 2.0;
    }
    const ck_ad2_config config = sized_config(n, batch, 146, faces, faces);
    ck_cheb_plan *plan = NULL;
    CHECK(ck_cheb_create_with_builder(&config, NULL, &plan, negative_row) == CK_AD2_PE);
    CHECK(plan == NULL);
    CHECK(ck_cheb_create_with_builder(&config, NULL, &plan, shift_row) == CK_AD2_OK);
    CHECK(ck_cheb_solve(plan, in, out) == CK_AD2_OK);
    CHECK(ck_ad2_solve(plan->ad2, in, repeat) == CK_AD2_OK);
    CHECK(memcmp(out, repeat, sizeof(out)) == 0);
    const ck_cheb_tracer_info growth = ck_cheb_plan_tracer_info(plan, 0);
    CHECK(growth.last_used == CK_CHEB_REPEATED && growth.reason == CK_CHEB_REASON_GROWTH);
    CHECK(growth.degree >= 26 && growth.degree <= 28 && growth.estimated_error == DBL_MAX);
    const ck_cheb_tracer_info overflow = ck_cheb_plan_tracer_info(plan, 1);
    CHECK(overflow.last_used == CK_CHEB_REPEATED && overflow.reason == CK_CHEB_REASON_NONFINITE);
    CHECK(overflow.degree == 2 && overflow.estimated_error == DBL_MAX);
    CHECK(ck_cheb_plan_tracer_info(plan, 2).last_used == CK_CHEB_CHEBYSHEV);
    CHECK(ck_cheb_plan_info(plan).fallback_tracers == 2);
    ck_cheb_plan_destroy(plan);
}

static void test_tolerance_horizons_and_arguments(void)
{
    enum { n = 8, cells = n * n };
    double input[cells], actual[cells], repeat[cells];
    const double faces[cells] = {0.0};
    for (size_t i = 0; i < cells; ++i) {
        input[i] = i == 3 ? 1.0 : 0.0;
    }
    ck_ad2_config config = sized_config(n, 1, 146, faces, faces);
    ck_cheb_plan *plan = NULL;
    ck_cheb_options options = {0.001, 1};
    CHECK(ck_cheb_plan_create(&config, &options, &plan) == CK_AD2_OK);
    CHECK(ck_cheb_solve(plan, input, actual) == CK_AD2_OK);
    const ck_cheb_tracer_info tolerance = ck_cheb_plan_tracer_info(plan, 0);
    CHECK(tolerance.last_used == CK_CHEB_REPEATED && tolerance.reason == CK_CHEB_REASON_TOLERANCE);
    CHECK(tolerance.estimated_error > options.tolerance && tolerance.estimated_error < DBL_MAX);
    CHECK(ck_ad2_solve(plan->ad2, input, repeat) == CK_AD2_OK);
    CHECK(memcmp(actual, repeat, sizeof(actual)) == 0);
    ck_cheb_plan_destroy(plan);

    const size_t horizons[] = {57, 513};
    for (size_t i = 0; i < sizeof(horizons) / sizeof(horizons[0]); ++i) {
        config = sized_config(n, 1, horizons[i], faces, faces);
        CHECK(ck_cheb_plan_create(&config, NULL, &plan) == CK_AD2_OK);
        CHECK(ck_cheb_plan_info(plan).ad2.steps == horizons[i]);
        CHECK(ck_cheb_solve(plan, input, actual) == CK_AD2_OK);
        const ck_cheb_tracer_info horizon = ck_cheb_plan_tracer_info(plan, 0);
        CHECK(horizon.last_used == CK_CHEB_REPEATED && horizon.reason == CK_CHEB_REASON_HORIZON);
        CHECK(ck_ad2_solve(plan->ad2, input, repeat) == CK_AD2_OK);
        CHECK(memcmp(actual, repeat, sizeof(actual)) == 0);
        ck_cheb_plan_destroy(plan);
    }
    options.degree = 65;
    CHECK(ck_cheb_plan_create(&config, &options, &plan) == CK_AD2_INVALID);
    CHECK(plan == NULL);
    options.degree = 1;
    options.tolerance = NAN;
    CHECK(ck_cheb_plan_create(&config, &options, &plan) == CK_AD2_NONFINITE);
    CHECK(ck_cheb_solve(NULL, input, actual) == CK_AD2_INVALID);
    CHECK(ck_cheb_plan_create(NULL, NULL, &plan) == CK_AD2_INVALID);
    CHECK(ck_cheb_plan_create(&config, NULL, NULL) == CK_AD2_INVALID);
    CHECK(ck_cheb_plan_tracer_info(NULL, 0).last_used == CK_CHEB_NOT_RUN);
    ck_cheb_plan_destroy(NULL);
}

int main(void)
{
    test_variable_flow_and_export();
    test_cyclic_shift_controls();
    test_tolerance_horizons_and_arguments();
    puts("Chebyshev native tests passed");
    return 0;
}
