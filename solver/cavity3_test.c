#include "cavity3.c"

#include <stdio.h>

#define CHECK(condition)                                                        \
    do {                                                                        \
        if (!(condition)) {                                                     \
            fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition);       \
            exit(EXIT_FAILURE);                                                 \
        }                                                                       \
    } while (0)

static const double parity[2][CK_PEC_COMPONENTS] = {
    {1, -1, -1, -1, 1, 1, -1, 1}, {-1, 1, -1, 1, -1, 1, -1, 1}};
static const int flux_partner[2][CK_PEC_COMPONENTS] = {
    {7, 6, -5, 8, -3, 2, 1, 4}, {-6, 7, 4, 3, 8, -1, 2, 5}};

static void compare_fields(const ck_pec_state *a, const ck_pec_state *b, size_t cells,
                           double tolerance)
{
    for (size_t i = 0; i < cells; ++i) {
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            CHECK(fabs(a[i].v[m] - b[i].v[m]) <= tolerance);
        }
    }
}

static void test_wall_algebra(void)
{
    for (enum pec_axis axis = PEC_X; axis <= PEC_Y; ++axis) {
        const enum pec_axis tangent = axis == PEC_X ? PEC_Y : PEC_X;
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            ck_pec_state q = {{0}}, wall = {{0}}, normal = {{0}};
            q.v[m] = 1;
            wall.v[m] = parity[axis][m];
            const int partner = flux_partner[axis][m];
            normal.v[abs(partner) - 1] = partner < 0 ? -1 : 1;
            const ck_pec_state reflected = pec_reflect(axis, q);
            const ck_pec_state flux = pec_flux(axis, q);
            compare_fields(&reflected, &wall, 1, 0);
            compare_fields(&flux, &normal, 1, 0);
            const ck_pec_state reflected_twice = pec_reflect(axis, reflected);
            const ck_pec_state flux_twice = pec_flux(axis, flux);
            compare_fields(&reflected_twice, &q, 1, 0);
            compare_fields(&flux_twice, &q, 1, 0);
            const ck_pec_state normal_reflected = pec_flux(axis, reflected);
            ck_pec_state reflected_normal = pec_reflect(axis, flux);
            for (size_t k = 0; k < CK_PEC_COMPONENTS; ++k) {
                reflected_normal.v[k] = -reflected_normal.v[k];
            }
            compare_fields(&normal_reflected, &reflected_normal, 1, 0);
            const ck_pec_state tangent_reflected = pec_flux(tangent, reflected);
            const ck_pec_state reflected_tangent = pec_reflect(axis, pec_flux(tangent, q));
            compare_fields(&tangent_reflected, &reflected_tangent, 1, 0);
        }
    }
}

/* Extend the line with two explicit ghost averages at each end. Then
 * reconstruct in +1 and -1 characteristics using an independent matrix. */
static void reference_line(enum pec_axis axis, int n, size_t stride, double scale,
                           const ck_pec_state *q, ck_pec_state *out)
{
    ck_pec_state extended[9];
    CHECK(n <= 5);
    for (int j = 0; j < n; ++j) {
        extended[j + 2] = q[(size_t)j * stride];
    }
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        extended[0].v[m] = parity[axis][m] * extended[3].v[m];
        extended[1].v[m] = parity[axis][m] * extended[2].v[m];
        extended[n + 2].v[m] = parity[axis][m] * extended[n + 1].v[m];
        extended[n + 3].v[m] = parity[axis][m] * extended[n].v[m];
    }
    ck_pec_state flux[6];
    for (int j = 0; j <= n; ++j) {
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            const int partner = flux_partner[axis][m];
            const double sign = partner < 0 ? -1 : 1;
            const size_t k = (size_t)(abs(partner) - 1);
            double plus[4], minus[4];
            for (int sample = 0; sample < 4; ++sample) {
                const ck_pec_state qj = extended[j + sample];
                plus[sample] = qj.v[m] + sign * qj.v[k];
                minus[sample] = qj.v[m] - sign * qj.v[k];
            }
            const double left = -plus[0] + 5 * plus[1] + 2 * plus[2];
            const double right = 2 * minus[1] + 5 * minus[2] - minus[3];
            flux[j].v[m] = (left - right) / 12;
        }
    }
    for (int j = 0; j < n; ++j) {
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            out[(size_t)j * stride].v[m] -= scale * (flux[j + 1].v[m] - flux[j].v[m]);
        }
    }
}

static void reference_euler(int n, double scale, const ck_pec_state *q, ck_pec_state *out)
{
    memcpy(out, q, (size_t)(n * n) * sizeof(*q));
    for (int line = 0; line < n; ++line) {
        reference_line(PEC_X, n, 1, scale, q + line * n, out + line * n);
        reference_line(PEC_Y, n, (size_t)n, scale, q + line, out + line);
    }
}

static void test_operator(int n)
{
    const size_t cells = (size_t)(n * n);
    const double time = 0.125 / n;
    ck_cavity3_plan *plan = NULL;
    CHECK(ck_cavity3_plan_create((size_t)n, time, 0.4, &plan) == CK_PEC_OK);
    CHECK(ck_cavity3_plan_info(plan).steps == 1);
    ck_pec_state input[25], actual[25], first[25], second[25], expected[25];
    for (size_t i = 0; i < cells; ++i) {
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            input[i].v[m] = sin((double)(19 * i + i * m + 7 * m)) * (double)(m + 1) / 8;
        }
    }
    for (enum pec_axis axis = PEC_X; axis <= PEC_Y; ++axis) {
        const size_t stride = axis == PEC_X ? 1 : (size_t)n;
        memcpy(actual, input, cells * sizeof(*input));
        memcpy(expected, input, cells * sizeof(*input));
        update_line(axis, (size_t)n, stride, plan->scale, input, actual);
        reference_line(axis, n, stride, plan->scale, input, expected);
        compare_fields(actual, expected, cells, 2e-14);
    }
    reference_euler(n, plan->scale, input, first);
    euler_step((size_t)n, plan->scale, input, actual);
    compare_fields(actual, first, cells, 2e-14);
    reference_euler(n, plan->scale, first, second);
    for (size_t i = 0; i < cells; ++i) {
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            second[i].v[m] = (3 * input[i].v[m] + second[i].v[m]) / 4;
        }
    }
    reference_euler(n, plan->scale, second, expected);
    for (size_t i = 0; i < cells; ++i) {
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            expected[i].v[m] = (input[i].v[m] + 2 * expected[i].v[m]) / 3;
        }
    }
    CHECK(ck_cavity3_solve(plan, input, actual, NULL, NULL) == CK_PEC_OK);
    compare_fields(actual, expected, cells, 2e-14);
    CHECK(ck_cavity3_solve(plan, input, input, NULL, NULL) == CK_PEC_OK);
    compare_fields(actual, input, cells, 0);
    ck_cavity3_plan_destroy(plan);
}

static void count_steps(size_t step, const ck_pec_state *field, size_t cells, void *context)
{
    size_t *count = context;
    CHECK(step == *count && field != NULL && cells == 49);
    ++*count;
}

static void test_api(void)
{
    enum { n = 7, cells = n * n };
    ck_pec_state input[cells], out[cells];
    const ck_pec_state constant = {{0, 0, 0, 0, 0, 0.5, 0, -0.25}};
    for (size_t i = 0; i < cells; ++i) {
        input[i] = constant;
    }
    ck_cavity3_plan *plan = NULL;
    CHECK(ck_cavity3_plan_create(n, 1.5, 0.4, &plan) == CK_PEC_OK);
    const ck_pec_info info = ck_cavity3_plan_info(plan);
    CHECK(info.n == n && info.steps == 27 && info.cfl <= 0.4);
    size_t count = 0;
    CHECK(ck_cavity3_solve(plan, input, out, count_steps, &count) == CK_PEC_OK);
    CHECK(count == info.steps + 1);
    compare_fields(input, out, cells, 0);
    input[1].v[0] = INFINITY;
    CHECK(ck_cavity3_solve(plan, input, out, NULL, NULL) == CK_PEC_NONFINITE);
    CHECK(ck_cavity3_solve(NULL, input, out, NULL, NULL) == CK_PEC_INVALID);
    for (size_t i = 0; i < cells; ++i) {
        compare_fields(&out[i], &constant, 1, 0);
    }
    ck_cavity3_plan_destroy(plan);
    CHECK(ck_cavity3_plan_create(1, 1.5, 0.4, &plan) == CK_PEC_INVALID && plan == NULL);
    CHECK(ck_cavity3_plan_create(n, 1.5, 0.5, &plan) == CK_PEC_INVALID);
    CHECK(ck_cavity3_plan_create(n, 0, 0.4, &plan) == CK_PEC_INVALID);
    CHECK(ck_cavity3_plan_create(n, NAN, 0.4, &plan) == CK_PEC_NONFINITE);
    CHECK(ck_cavity3_plan_create(SIZE_MAX, 1.5, 0.4, &plan) == CK_PEC_INVALID);
    CHECK(ck_cavity3_plan_create(n, 1.5, 0.4, NULL) == CK_PEC_INVALID);
    ck_cavity3_plan_destroy(NULL);
}

int main(void)
{
    test_wall_algebra();
    test_operator(2);
    test_operator(5);
    test_api();
    puts("Cavity3 tests passed");
    return 0;
}
