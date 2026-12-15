#include "mx2.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(condition)                                                        \
    do {                                                                        \
        if (!(condition)) {                                                     \
            fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition);       \
            exit(EXIT_FAILURE);                                                 \
        }                                                                       \
    } while (0)

static void constant_and_input_checks(void)
{
    enum { n = 7, cells = n * n };
    ck_mx2_state input[cells], out[cells], copy[cells];
    const ck_mx2_state state = {{-0.75, 0.5, 0.375, -0.125, 0.0625, -0.25}};
    for (size_t i = 0; i < cells; ++i) {
        input[i] = state;
    }
    ck_mx2_plan *p = NULL;
    CHECK(ck_mx2_plan_create(n, 0.137, 0.4, &p) == CK_MX2_OK);
    const ck_mx2_info info = ck_mx2_plan_info(p);
    CHECK(info.n == n && info.steps == 5 && info.cfl <= 0.4);
    CHECK(ck_mx2_solve(p, input, out) == CK_MX2_OK);
    CHECK(memcmp(input, out, sizeof(out)) == 0);
    memcpy(copy, input, sizeof(input));
    CHECK(ck_mx2_solve(p, copy, copy) == CK_MX2_OK);
    CHECK(memcmp(input, copy, sizeof(input)) == 0);
    copy[0].v[CK_MX2_EX] = NAN;
    CHECK(ck_mx2_solve(p, copy, out) == CK_MX2_NONFINITE);
    CHECK(memcmp(input, out, sizeof(input)) == 0);
    ck_mx2_plan_destroy(p);
    CHECK(ck_mx2_plan_create(2, 0.137, 0.4, &p) == CK_MX2_INVALID && p == NULL);
    CHECK(ck_mx2_plan_create(SIZE_MAX, 0.137, 0.4, &p) == CK_MX2_INVALID && p == NULL);
    CHECK(ck_mx2_plan_create(n, 0.0, 0.4, &p) == CK_MX2_INVALID && p == NULL);
    CHECK(ck_mx2_plan_create(n, 0.137, 0.41, &p) == CK_MX2_INVALID && p == NULL);
    CHECK(ck_mx2_plan_create(n, INFINITY, 0.4, &p) == CK_MX2_NONFINITE && p == NULL);
    ck_mx2_plan_destroy(NULL);
}

static void axis_nullspace(void)
{
    enum { n = 9, cells = n * n };
    ck_mx2_state input[cells] = {{{0}}}, out[cells];
    for (size_t axis = 0; axis < 2; ++axis) {
        for (size_t y = 0; y < n; ++y) {
            for (size_t x = 0; x < n; ++x) {
                input[y * n + x] = (ck_mx2_state){{0}};
                const double value = (double)(axis == 0 ? x : y);
                input[y * n + x].v[axis == 0 ? CK_MX2_EX : CK_MX2_EY] = value;
                input[y * n + x].v[axis == 0 ? CK_MX2_BX : CK_MX2_BY] = -value;
            }
        }
        ck_mx2_plan *p = NULL;
        CHECK(ck_mx2_plan_create(n, 0.137, 0.4, &p) == CK_MX2_OK);
        CHECK(ck_mx2_solve(p, input, out) == CK_MX2_OK);
        for (size_t i = 0; i < cells; ++i) {
            for (size_t m = 0; m < CK_MX2_COMPONENTS; ++m) {
                CHECK(input[i].v[m] == out[i].v[m]);
            }
        }
        ck_mx2_plan_destroy(p);
    }
}

int main(void)
{
    constant_and_input_checks();
    axis_nullspace();
    puts("Maxwell native tests passed.");
    return EXIT_SUCCESS;
}
