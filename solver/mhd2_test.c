/* Compile this file on its own to exercise the flux and flattening internals. */
#include "mhd2.c"

#include <stdio.h>

#define CHECK(condition)                                                            \
    do {                                                                            \
        if (!(condition)) {                                                         \
            fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition);           \
            exit(EXIT_FAILURE);                                                     \
        }                                                                           \
    } while (0)

struct observed {
    size_t steps, cells;
    double time;
};

static void check_progress(size_t step, double time, const ck_mhd2_state *q, size_t cells,
                            void *context)
{
    struct observed *trace = context;
    CHECK(step == trace->steps && (step == 0 || time > trace->time));
    CHECK(cells == trace->cells);
    for (size_t i = 0; i < cells; ++i) {
        CHECK(mhd2_classify(q + i, mhd2_primitives(q + i)) == CK_MHD2_OK);
    }
    trace->time = time;
    ++trace->steps;
}

static void test_constant_and_invalid(void)
{
    enum { n = 5, cells = n * n };
    const ck_mhd2_state constant = {{1.0, 0.05, -0.2, 0.1, -0.1, 0.2, 0.3, 2.0, -0.04}};
    ck_mhd2_state q[cells], out[cells];
    for (size_t i = 0; i < cells; ++i) {
        q[i] = constant;
    }
    ck_mhd2_report report = {0};
    ck_mhd2_config config = {n, 8, 0.1};
    CHECK(ck_mhd2_solve(&config, q, out, &report) == CK_MHD2_OK);
    CHECK(memcmp(q, out, sizeof(q)) == 0);
    CHECK(report.steps > 0 && report.retries == 0 && report.flattened == 0);
    const size_t steps = report.steps;
    q[3].q[CK_MHD2_RHO] = 0.0;
    CHECK(ck_mhd2_solve(&config, q, out, &report) == CK_MHD2_INADMISSIBLE);
    CHECK(out[3].q[CK_MHD2_RHO] == constant.q[CK_MHD2_RHO] && report.steps == steps);
    q[3] = constant;
    q[3].q[CK_MHD2_PSI] = NAN;
    CHECK(ck_mhd2_solve(&config, q, out, &report) == CK_MHD2_NONFINITE);
    CHECK(out[3].q[CK_MHD2_PSI] == constant.q[CK_MHD2_PSI]);
    config.n = SIZE_MAX;
    CHECK(ck_mhd2_solve(&config, q, out, &report) == CK_MHD2_INVALID);
    CHECK(ck_mhd2_solve(NULL, q, out, &report) == CK_MHD2_INVALID);
}

static void test_glm_and_flattening(void)
{
    const ck_mhd2_state a = {{1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.5, 0.0}};
    const ck_mhd2_state b = {{1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.51, 0.0}};
    const ck_mhd2_state c = {{1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.15, 0.0}};
    ck_mhd2_state lo, hi;
    mhd2_native_traces(&a, &b, &c, false, &lo, &hi);
    CHECK(mhd2_classify(&hi, mhd2_primitives(&hi)) == CK_MHD2_INADMISSIBLE);
    mhd2_face minus, plus;
    mhd2_stats stats = {0};
    mhd2_traces(&a, &b, &c, false, &minus, &plus, &stats);
    CHECK(stats.flattened == 1 && stats.status == CK_MHD2_OK);
    CHECK(memcmp(&b, &minus.q, sizeof(b)) == 0 && memcmp(&b, &plus.q, sizeof(b)) == 0);

    ck_mhd2_state q = a;
    q.q[CK_MHD2_BX] = -0.2;
    q.q[CK_MHD2_BY] = 0.3;
    q.q[CK_MHD2_PSI] = 0.125;
    const mhd2_primitive v = mhd2_primitives(&q);
    const mhd2_face fx = mhd2_physical(q, false, v), fy = mhd2_physical(q, true, v);
    CHECK(fx.flux.q[CK_MHD2_BX] == 0.125 && fy.flux.q[CK_MHD2_BY] == 0.125);
    CHECK(fx.flux.q[CK_MHD2_PSI] == 9.0 * q.q[CK_MHD2_BX]);
    CHECK(fy.flux.q[CK_MHD2_PSI] == 9.0 * q.q[CK_MHD2_BY]);
    CHECK(fx.speed == 3.0 && fy.speed == 3.0);
}

static void test_parallel_periodic(void)
{
    enum { n = 16, cells = n * n };
    ck_mhd2_state q[cells], single[cells], parallel[cells];
    const double turn = 2.0 * acos(-1.0);
    for (size_t y = 0; y < n; ++y) {
        for (size_t x = 0; x < n; ++x) {
            const double sx = sin(turn * (double)x / n);
            const double sy = sin(turn * (double)y / n);
            q[y * n + x] = (ck_mhd2_state){{1.0, -0.1 * sy, 0.1 * sx, 0.0,
                                            -0.2 * sy, 0.2 * sx, 0.0, 1.5, 0.05 * sx}};
        }
    }
    ck_mhd2_config config = {n, 1, 0.05};
    ck_mhd2_report a, b;
    CHECK(ck_mhd2_solve(&config, q, single, &a) == CK_MHD2_OK);
    config.workers = 8;
    struct observed trace = {.cells = cells};
    memcpy(parallel, q, sizeof(q));
    CHECK(ck_mhd2_solve_observed(&config, parallel, parallel, &b, check_progress, &trace) == CK_MHD2_OK);
    CHECK(a.steps == b.steps && a.retries == b.retries && trace.steps == b.steps + 1);
    CHECK(trace.time == config.final_time && b.max_stage_cfl <= 0.45);
    CHECK(memcmp(single, parallel, sizeof(single)) == 0);
    for (size_t m = 0; m < CK_MHD2_COMPONENTS; ++m) {
        double drift = 0.0;
        for (size_t i = 0; i < cells; ++i) {
            drift += single[i].q[m] - q[i].q[m];
        }
        CHECK(fabs(drift) < 1e-12);
    }
}

int main(void)
{
    test_constant_and_invalid();
    test_glm_and_flattening();
    test_parallel_periodic();
    puts("MHD2 native tests passed");
    return 0;
}
