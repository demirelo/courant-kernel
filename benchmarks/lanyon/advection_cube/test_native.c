#include "adapter.h"

#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

typedef ck_advection_cube_status (*solver_fn)(
    const ck_advection_cube_config *, const double *, double *, ck_advection_cube_stats *,
    ck_advection_cube_observer, void *);
typedef ck_advection_cube_status (*observed_solver_fn)(
    const ck_advection_cube_config *, const double *, double *, ck_advection_cube_stats *,
    ck_advection_cube_stage_observer, void *);

static const solver_fn plain[] = {
    ck_advection_cube_solve, ck_advection_cube_public_guarded_solve, ck_advection_cube_public_raw_solve,
};
static const observed_solver_fn observed[] = {
    ck_advection_cube_solve_observed, ck_advection_cube_public_guarded_solve_observed,
    ck_advection_cube_public_raw_solve_observed,
};

static size_t neighbor(size_t i, size_t n, size_t stride, int forward)
{
    const size_t coord = (i / stride) % n;
    if (forward) {
        return coord == n - 1 ? i - (n - 1) * stride : i + stride;
    }
    return coord == 0 ? i + (n - 1) * stride : i - stride;
}

static double slope(const double *q, size_t i, size_t n, size_t stride)
{
    const double left = q[i] - q[neighbor(i, n, stride, 0)];
    const double right = q[neighbor(i, n, stride, 1)] - q[i];
    if (left > 0.0 && right > 0.0) {
        return fmin(left, right);
    }
    if (left < 0.0 && right < 0.0) {
        return fmax(left, right);
    }
    return 0.0;
}

static double upwind_face(const double *q, size_t i, size_t n, size_t stride, double velocity)
{
    if (velocity >= 0.0) {
        return velocity * (q[i] + 0.5 * slope(q, i, n, stride));
    }
    const size_t j = neighbor(i, n, stride, 1);
    return velocity * (q[j] - 0.5 * slope(q, j, n, stride));
}

static void reference_euler(const ck_advection_cube_config *config, const double *q, double *out)
{
    const size_t n = config->n;
    for (size_t i = 0; i < n * n * n; ++i) {
        size_t stride = 1;
        double change = 0.0;
        for (size_t axis = 0; axis < 3; ++axis) {
            const double velocity = config->velocity[axis];
            change += upwind_face(q, i, n, stride, velocity) -
                      upwind_face(q, neighbor(i, n, stride, 0), n, stride, velocity);
            stride *= n;
        }
        out[i] = q[i] - (config->dt * (double)n) * change;
    }
}

typedef struct {
    size_t seen, cells;
    const double *expect[4];
} trace;

static int check_stage(size_t step, int phase, const double *field, size_t cells, void *context)
{
    trace *info = context;
    assert(info->seen < 4 && cells == info->cells && phase == (int)info->seen);
    assert(step == (phase == CK_ADVECTION_CUBE_INITIAL ? 0 : 1));
    for (size_t i = 0; i < cells; ++i) {
        assert(fabs(field[i] - info->expect[phase][i]) <= 1e-15);
    }
    ++info->seen;
    return 0;
}

static int abort_on_second(size_t step, int phase, const double *field, size_t cells, void *context)
{
    (void)step;
    (void)field;
    (void)cells;
    (void)context;
    return phase == CK_ADVECTION_CUBE_EULER2;
}

static void test_small(void)
{
    const size_t sizes[] = {1, 2, 3, 5};
    const double speeds[][3] = {{1, -0.5, 0.25}, {-1, 0.5, -0.25}, {1, 0, -0.5}, {0, 0, 0}};
    for (size_t g = 0; g < sizeof sizes / sizeof *sizes; ++g) {
        const size_t n = sizes[g], cells = n * n * n;
        double q[125], first[125], second[125], result[125], out[125], replay[125];
        for (size_t i = 0; i < cells; ++i) {
            q[i] = ((double)((i * i + 3 * i + i / n) % 17) - 8.0) / 16.0;
        }
        for (size_t v = 0; v < sizeof speeds / sizeof *speeds; ++v) {
            ck_advection_cube_config config = {n, 1, 1.0 / (16.0 * (double)n), {0}};
            memcpy(config.velocity, speeds[v], sizeof(config.velocity));
            reference_euler(&config, q, first);
            reference_euler(&config, first, second);
            for (size_t i = 0; i < cells; ++i) {
                result[i] = 0.5 * q[i] + 0.5 * second[i];
            }
            for (size_t p = 0; p < (v < 2 ? 3u : 2u); ++p) {
                trace info = {.cells = cells, .expect = {q, first, second, result}};
                ck_advection_cube_stats stats;
                assert(observed[p](&config, q, out, &stats, check_stage, &info) == CK_ADVECTION_CUBE_OK);
                assert(info.seen == 4 && stats.steps == 1 && stats.rhs_evaluations == 2 && stats.time == config.dt);
                assert(stats.boundary_mass == 0 && stats.first_stage_flux == 0 && stats.second_stage_flux == 0);
                memcpy(replay, q, cells * sizeof(*q));
                assert(plain[p](&config, replay, replay, &stats, NULL, NULL) == CK_ADVECTION_CUBE_OK);
                assert(memcmp(out, replay, cells * sizeof(*out)) == 0);
            }
        }
    }
}

static void test_rejections(void)
{
    ck_advection_cube_config config = {2, 1, 1.0 / 16.0, {1, 0, -0.5}};
    ck_advection_cube_stats stats;
    double q[8] = {0.25, -0.25, 0.25, -0.25, -0.5, -0.25, 0.5, 0.25};
    double sentinel[8] = {1, 2, 3, 4, 5, 6, 7, 8}, out[8];
    memcpy(out, sentinel, sizeof out);
    assert(plain[2](&config, q, out, &stats, NULL, NULL) == CK_ADVECTION_CUBE_NONFINITE);
    assert(memcmp(out, sentinel, sizeof out) == 0);
    for (size_t p = 0; p < 2; ++p) {
        assert(observed[p](&config, q, out, &stats, abort_on_second, NULL) == CK_ADVECTION_CUBE_ABORTED);
        assert(memcmp(out, sentinel, sizeof out) == 0);
    }
    config.dt = 1.0;
    assert(plain[0](&config, q, out, &stats, NULL, NULL) == CK_ADVECTION_CUBE_STABILITY);
    config.dt = -1.0;
    assert(plain[0](&config, q, out, &stats, NULL, NULL) == CK_ADVECTION_CUBE_INVALID);
    config.dt = 0.0;
    assert(plain[0](&config, q, out, &stats, NULL, NULL) == CK_ADVECTION_CUBE_OK);
    assert(memcmp(out, q, sizeof out) == 0);
    memcpy(out, sentinel, sizeof out);
    config.velocity[2] = INFINITY;
    assert(plain[0](&config, q, out, &stats, NULL, NULL) == CK_ADVECTION_CUBE_NONFINITE);
    config.velocity[2] = 0.0;
    config.n = SIZE_MAX;
    assert(plain[0](&config, q, out, &stats, NULL, NULL) == CK_ADVECTION_CUBE_INVALID);
    config.n = 2;
    q[0] = NAN;
    assert(plain[0](&config, q, out, &stats, NULL, NULL) == CK_ADVECTION_CUBE_NONFINITE);
    assert(memcmp(out, sentinel, sizeof out) == 0);
}

static void test_fluctuations(void)
{
    for (int axis = 0; axis < 3; ++axis) {
        double velocity[3] = {1.0, -0.5, 0.25};
        double minus, plus;
        velocity[axis] = -0.0;
        ck_advection_cube_public_fluctuations(axis, 0, velocity, -0.25, 0.75, &minus, &plus);
        assert(isnan(minus) && isnan(plus));
        ck_advection_cube_public_fluctuations(axis, 1, velocity, -0.25, 0.75, &minus, &plus);
        assert(minus == 0.0 && plus == 0.0);
        for (int sign = -1; sign <= 1; sign += 2) {
            const double tiny = (double)sign * nextafter(0.0, INFINITY);
            velocity[axis] = tiny;
            double raw_minus, raw_plus;
            ck_advection_cube_public_fluctuations(axis, 0, velocity, 0.0, 1.0, &raw_minus, &raw_plus);
            ck_advection_cube_public_fluctuations(axis, 1, velocity, 0.0, 1.0, &minus, &plus);
            assert(isfinite(minus) && isfinite(plus) && minus + plus == tiny);
            assert(memcmp(&minus, &raw_minus, sizeof minus) == 0 && memcmp(&plus, &raw_plus, sizeof plus) == 0);
        }
    }
}

int main(void)
{
    test_small();
    test_rejections();
    test_fluctuations();
    return 0;
}
