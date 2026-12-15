#include "adapter.h"

#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

typedef ck_burgers_plane_status (*solve_fn)(
    const ck_burgers_plane_config *, const double *, double *, ck_burgers_plane_stats *,
    ck_burgers_plane_observer, void *);

static const solve_fn solvers[] = {
    ck_burgers_plane_solve, ck_burgers_plane_public_guarded_solve, ck_burgers_plane_public_raw_solve
};

static void check_waves(void)
{
    const double pairs[][2] = {{-0.6, 0.2}, {0.6, -0.3}, {-0.4, -0.4}, {0.4, 0.4}};
    for (int axis = 0; axis < 2; ++axis) {
        double minus, plus;
        ck_burgers_plane_public_fluctuations(axis, 0, -0.0, 0.0, &minus, &plus);
        assert(isnan(minus) && isnan(plus));
        ck_burgers_plane_public_fluctuations(axis, 1, 0.0, -0.0, &minus, &plus);
        assert(minus == 0 && plus == 0);
        for (size_t i = 0; i < sizeof(pairs) / sizeof(*pairs); ++i) {
            const double l = pairs[i][0], r = pairs[i][1];
            const double jump_flux = 0.5 * (r * r - l * l);
            const double viscosity = fmax(fabs(l), fabs(r)) * (r - l);
            for (int guard = 0; guard < 2; ++guard) {
                ck_burgers_plane_public_fluctuations(axis, guard, l, r, &minus, &plus);
                assert(fabs(minus - 0.5 * (jump_flux - viscosity)) <= 4 * DBL_EPSILON);
                assert(fabs(plus - 0.5 * (jump_flux + viscosity)) <= 4 * DBL_EPSILON);
            }
        }
    }
}

static void check_signed_fields(void)
{
    const double initial[] = {-0.3, 0.2, 0.5, -0.7, -0.1, 0.6, 0.05, 0.35, -0.45};
    double native[9], pinned[9];
    ck_burgers_plane_stats first, second;
    for (int px = 0; px < 2; ++px) {
        for (int py = 0; py < 2; ++py) {
            const ck_burgers_plane_config cfg = {3, 4, 0.05, 1.0, px, py};
            assert(solvers[0](&cfg, initial, native, &first, NULL, NULL) == CK_BURGERS_PLANE_OK);
            for (size_t s = 1; s < sizeof(solvers) / sizeof(*solvers); ++s) {
                assert(solvers[s](&cfg, initial, pinned, &second, NULL, NULL) == CK_BURGERS_PLANE_OK);
                assert(second.steps == 4 && second.rhs_evaluations == 8 && second.time == 0.2);
                assert(fabs(first.boundary_mass - second.boundary_mass) <= 1e-13);
                for (size_t i = 0; i < 9; ++i) {
                    assert(fabs(native[i] - pinned[i]) <= 1e-13);
                }
            }
        }
    }
}

static int stop_after_step(size_t step, const double *current, const double *stage1,
                           const ck_burgers_plane_stats *stats, void *context)
{
    size_t *calls = context;
    assert(step == *calls && stats->steps == step && stats->rhs_evaluations == 2 * step);
    assert(current != NULL && ((stage1 == NULL) == (step == 0)));
    ++*calls;
    return step == 1;
}

static void check_driver(solve_fn solve)
{
    const ck_burgers_plane_config cfg = {3, 3, 0.05, 1, 1, 0};
    const double initial[9] = {0.1, 0.3, 0.5, 0.2, 0.4, 0.6, 0.15, 0.35, 0.55};
    const double zero[9] = {0};
    double expected[9], data[10];
    ck_burgers_plane_stats stats;
    assert(solve(&cfg, initial, expected, &stats, NULL, NULL) == CK_BURGERS_PLANE_OK);
    memcpy(data, initial, sizeof(initial));
    assert(solve(&cfg, data, data, &stats, NULL, NULL) == CK_BURGERS_PLANE_OK);
    assert(memcmp(data, expected, sizeof(expected)) == 0);
    memcpy(data, initial, sizeof(initial));
    assert(solve(&cfg, data, data + 1, &stats, NULL, NULL) == CK_BURGERS_PLANE_OK);
    assert(memcmp(data + 1, expected, sizeof(expected)) == 0);
    memcpy(data + 1, initial, sizeof(initial));
    assert(solve(&cfg, data + 1, data, &stats, NULL, NULL) == CK_BURGERS_PLANE_OK);
    assert(memcmp(data, expected, sizeof(expected)) == 0);

    memcpy(data, zero, sizeof(zero));
    size_t calls = 0;
    assert(solve(&cfg, initial, data, &stats, stop_after_step, &calls) == CK_BURGERS_PLANE_ABORTED);
    assert(calls == 2 && memcmp(data, zero, sizeof(zero)) == 0);

    ck_burgers_plane_config changed = cfg;
    changed.n = SIZE_MAX;
    assert(solve(&changed, initial, data, &stats, NULL, NULL) == CK_BURGERS_PLANE_INVALID);
    changed = cfg;
    changed.steps = SIZE_MAX;
    assert(solve(&changed, initial, data, &stats, NULL, NULL) == CK_BURGERS_PLANE_INVALID);
    changed = cfg;
    changed.periodic_y = 2;
    assert(solve(&changed, initial, data, &stats, NULL, NULL) == CK_BURGERS_PLANE_INVALID);
    changed = cfg;
    changed.dt = NAN;
    assert(solve(&changed, initial, data, &stats, NULL, NULL) == CK_BURGERS_PLANE_NONFINITE);
    changed = cfg;
    changed.steps = 1;
    changed.dt = DBL_MAX;
    assert(solve(&changed, initial, data, &stats, NULL, NULL) == CK_BURGERS_PLANE_STABILITY);
    double bad[9] = {INFINITY};
    assert(solve(&cfg, bad, data, &stats, NULL, NULL) == CK_BURGERS_PLANE_NONFINITE);
    bad[0] = -1.01;
    assert(solve(&cfg, bad, data, &stats, NULL, NULL) == CK_BURGERS_PLANE_INVALID);

    /* Rounded 2*(dt*3)*M equals the down-rounded 1/3, but the exact
     * product of these binary64 inputs exceeds real 1/3. */
    changed = (ck_burgers_plane_config){3, 1, 0x1.26e978d4fdf3bp-7, 0x1.8b0fcd6e9e066p+2, 1, 1};
    assert(2 * (changed.dt * (double)changed.n) * changed.speed_bound == 1.0 / 3);
    assert(solve(&changed, initial, data, &stats, NULL, NULL) == CK_BURGERS_PLANE_STABILITY);
    assert(memcmp(data, zero, sizeof(zero)) == 0);
    changed.speed_bound = 0x1.8b0fcd6e9e064p+2;
    assert(solve(&changed, initial, data, &stats, NULL, NULL) == CK_BURGERS_PLANE_OK);
}

static void check_zero_field(void)
{
    const ck_burgers_plane_config cfg = {3, 1, 0.03, 1, 1, 1};
    const double initial[9] = {0};
    double out[9];
    ck_burgers_plane_stats stats;
    for (size_t s = 0; s < 2; ++s) {
        assert(solvers[s](&cfg, initial, out, &stats, NULL, NULL) == CK_BURGERS_PLANE_OK);
        for (size_t i = 0; i < 9; ++i) {
            assert(out[i] == 0);
        }
    }
    out[0] = 42;
    assert(solvers[2](&cfg, initial, out, &stats, NULL, NULL) == CK_BURGERS_PLANE_NONFINITE);
    assert(out[0] == 42 && memcmp(out + 1, initial + 1, 8 * sizeof(double)) == 0);
}

int main(void)
{
    check_waves();
    check_signed_fields();
    for (size_t s = 0; s < sizeof(solvers) / sizeof(*solvers); ++s) {
        check_driver(solvers[s]);
    }
    check_zero_field();
    puts("planar Burgers native smoke passed");
    return 0;
}
