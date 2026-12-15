#include "burgers2_internal.h"

#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { CAPACITY = 5 * 3 * 9 };

static void fill_state(double *state, size_t capacity, size_t modes)
{
    for (size_t k = 0; k < capacity; ++k) {
        state[k] = k % modes == 0 ? 0.2 : 0.001 * (double)(k % 5);
    }
}

static void smoke_grid(size_t nx, size_t ny, int degree)
{
    const size_t modes = (size_t)(degree + 1) * (size_t)(degree + 1);
    const size_t values = nx * ny * modes;
    const ck_burgers2_config config = {nx, ny, degree, 0.1};
    const ck_burgers2_components *ops = degree == 1 ? &ck_burgers2_ops_generated_p1 :
                                                    &ck_burgers2_ops_generated_p2;
    double initial[CAPACITY], output[CAPACITY], work[CAPACITY + 1], rhs[CAPACITY];
    ck_burgers2_stats stats;
    assert(values <= CAPACITY);
    fill_state(initial, values, modes);
    assert(ck_burgers2_rhs(config, ops, initial, rhs) == CK_BURGERS2_OK);
    assert(ck_burgers2_solve(config, initial, output, &stats) == CK_BURGERS2_OK);
    assert(stats.time == config.final_time && stats.rhs_evaluations == 3 * stats.steps);
    assert(stats.x_face_nodes == 4 * nx * ny * stats.rhs_evaluations);
    assert(stats.y_face_nodes == stats.x_face_nodes && stats.max_stage_bound <= 1);
    assert(stats.max_mass_drift <= 1e-11);
    for (size_t k = 0; k < values; ++k) {
        assert(isfinite(rhs[k]) && isfinite(output[k]));
    }
    const size_t bytes = values * sizeof(*output);
    memcpy(work, initial, bytes);
    assert(ck_burgers2_rhs(config, ops, work, work) == CK_BURGERS2_INVALID);
    assert(ck_burgers2_rhs(config, ops, work, work + 1) == CK_BURGERS2_INVALID);
    assert(memcmp(work, initial, bytes) == 0);
    assert(ck_burgers2_solve(config, work, work, &stats) == CK_BURGERS2_OK);
    assert(memcmp(work, output, bytes) == 0);
    memcpy(work, initial, bytes);
    assert(ck_burgers2_solve(config, work, work + 1, &stats) == CK_BURGERS2_OK);
    assert(memcmp(work + 1, output, bytes) == 0);
    memcpy(work + 1, initial, bytes);
    assert(ck_burgers2_solve(config, work + 1, work, &stats) == CK_BURGERS2_OK);
    assert(memcmp(work, output, bytes) == 0);
}

static void smoke_rejection(int degree)
{
    const size_t modes = (size_t)(degree + 1) * (size_t)(degree + 1);
    const ck_burgers2_config good = {2, 1, degree, 0.004};
    const ck_burgers2_config invalid[] = {
        {0, 1, degree, 0.004}, {2, 0, degree, 0.004},
        {SIZE_MAX, 2, degree, 0.004}, {2, SIZE_MAX, degree, 0.004},
        {2, 1, 0, 0.004}, {2, 1, 3, 0.004},
        {2, 1, degree, 0.0}, {2, 1, degree, INFINITY},
    };
    double initial[18] = {0}, out[18] = {0};
    ck_burgers2_stats stats;
    for (size_t k = 0; k < sizeof(invalid) / sizeof(invalid[0]); ++k) {
        assert(ck_burgers2_solve(invalid[k], initial, out, &stats) == CK_BURGERS2_INVALID);
    }
    assert(ck_burgers2_solve(good, NULL, out, &stats) == CK_BURGERS2_INVALID);
    assert(ck_burgers2_solve(good, initial, NULL, &stats) == CK_BURGERS2_INVALID);
    assert(ck_burgers2_solve(good, initial, out, NULL) == CK_BURGERS2_INVALID);
    assert(ck_burgers2_solve_with(good, NULL, initial, out, &stats) == CK_BURGERS2_INVALID);
    initial[0] = NAN;
    assert(ck_burgers2_solve(good, initial, out, &stats) == CK_BURGERS2_NONFINITE);
    initial[0] = 1.01;
    assert(ck_burgers2_solve(good, initial, out, &stats) == CK_BURGERS2_STAGE_BOUND);
    assert(stats.rhs_evaluations == 0);
    initial[0] = -1;
    initial[modes] = -0.5;
    initial[modes + 1] = -0.5;
    assert(ck_burgers2_solve(good, initial, out, &stats) == CK_BURGERS2_STAGE_BOUND);
    assert(stats.steps == 0 && stats.rhs_evaluations == 1 && stats.max_stage_bound > 1);
    for (size_t k = 0; k < sizeof(out) / sizeof(out[0]); ++k) {
        assert(out[k] == 0);
    }
}

int main(void)
{
    for (int degree = 1; degree <= 2; ++degree) {
        smoke_grid(1, 1, degree);
        smoke_grid(5, 1, degree);
        smoke_grid(1, 3, degree);
        smoke_grid(5, 3, degree);
        smoke_rejection(degree);
    }
    puts("PASS Burgers2 C11 smoke");
    return 0;
}
