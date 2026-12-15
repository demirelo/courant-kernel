#include "pec.c"

#include <stdio.h>

#define CHECK(condition)                                                            \
    do {                                                                            \
        if (!(condition)) {                                                         \
            fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition);           \
            exit(EXIT_FAILURE);                                                     \
        }                                                                           \
    } while (0)

static void compare(ck_pec_state a, ck_pec_state b, double sign)
{
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        CHECK(a.v[m] == sign * b.v[m]);
    }
}

static void test_wall_algebra(void)
{
    static const double parity[2][CK_PEC_COMPONENTS] = {
        {1, -1, -1, -1, 1, 1, -1, 1}, {-1, 1, -1, 1, -1, 1, -1, 1}};
    static const int pairs[2][CK_PEC_COMPONENTS] = {
        {7, 6, -5, 8, -3, 2, 1, 4}, {-6, 7, 4, 3, 8, -1, 2, 5}};
    for (enum pec_axis axis = PEC_X; axis <= PEC_Y; ++axis) {
        const enum pec_axis tangent = axis == PEC_X ? PEC_Y : PEC_X;
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            ck_pec_state q = {{0.0}}, expected_flux = {{0.0}};
            q.v[m] = 1.0;
            const int pair = pairs[axis][m];
            expected_flux.v[abs(pair) - 1] = pair < 0 ? -1.0 : 1.0;
            compare(pec_flux(axis, q), expected_flux, 1.0);
            const ck_pec_state reflected = pec_reflect(axis, q);
            compare(reflected, q, parity[axis][m]);
            compare(pec_reflect(axis, reflected), q, 1.0);
            compare(pec_flux(axis, pec_flux(axis, q)), q, 1.0);
            compare(pec_physical(axis, pec_characteristics(axis, q)), q, 1.0);
            compare(pec_flux(axis, reflected), pec_reflect(axis, pec_flux(axis, q)), -1.0);
            compare(pec_flux(tangent, reflected), pec_reflect(axis, pec_flux(tangent, q)), 1.0);
            compare(pec_reflect(tangent, reflected), pec_reflect(axis, pec_reflect(tangent, q)), 1.0);
        }
        const ck_pec_state center = {{3, -2, 5, 1, 0.5, -0.25, 0.75, -0.5}};
        const ck_pec_state after = {{-5, 1, 2, 0, 0.25, 0.75, -0.5, 0.25}};
        ck_pec_state lo, hi, ghost_lo, ghost_hi;
        pec_reconstruct(axis, pec_reflect(axis, center), center, after, &lo, &hi);
        pec_reconstruct(axis, pec_reflect(axis, after), pec_reflect(axis, center), center,
                        &ghost_lo, &ghost_hi);
        compare(ghost_hi, pec_reflect(axis, lo), 1.0);
        compare(ghost_lo, pec_reflect(axis, hi), 1.0);
        for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
            if (parity[axis][m] == -1.0) {
                CHECK(lo.v[m] + ghost_hi.v[m] == 0.0);
            }
        }
    }
}

static void test_api(void)
{
    enum { n = 7, cells = n * n };
    ck_pec_state q[cells], out[cells];
    const ck_pec_state constant = {{0, 0, 0, 0, 0, 0.5, 0, -0.25}};
    for (size_t i = 0; i < cells; ++i) {
        q[i] = constant;
    }
    ck_pec_plan *plan = NULL;
    CHECK(ck_pec_plan_create(n, 1.5, 0.4, &plan) == CK_PEC_OK);
    const ck_pec_info info = ck_pec_plan_info(plan);
    CHECK(info.n == n && info.steps == 27 && info.cfl <= 0.4);
    CHECK(ck_pec_solve(plan, q, out) == CK_PEC_OK);
    CHECK(memcmp(q, out, sizeof(q)) == 0);
    CHECK(ck_pec_solve(plan, q, q) == CK_PEC_OK);
    CHECK(memcmp(q, out, sizeof(q)) == 0);
    q[1].v[0] = INFINITY;
    CHECK(ck_pec_solve(plan, q, out) == CK_PEC_NONFINITE);
    for (size_t i = 0; i < cells; ++i) {
        compare(out[i], constant, 1.0);
    }
    ck_pec_plan_destroy(plan);
    CHECK(ck_pec_plan_create(2, 1.5, 0.4, &plan) == CK_PEC_INVALID && plan == NULL);
    CHECK(ck_pec_plan_create(n, 1.5, 0.5, &plan) == CK_PEC_INVALID);
    CHECK(ck_pec_plan_create(n, 0.0, 0.4, &plan) == CK_PEC_INVALID);
    CHECK(ck_pec_plan_create(n, NAN, 0.4, &plan) == CK_PEC_NONFINITE);
    CHECK(ck_pec_plan_create(SIZE_MAX, 1.5, 0.4, &plan) == CK_PEC_INVALID);
    CHECK(ck_pec_plan_create(n, 1.5, 0.4, NULL) == CK_PEC_INVALID);
    CHECK(ck_pec_solve(NULL, q, out) == CK_PEC_INVALID);
    ck_pec_plan_destroy(NULL);
}

int main(void)
{
    test_wall_algebra();
    test_api();
    puts("PHM PEC native tests passed");
    return 0;
}
