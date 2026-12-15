#include "adapter.h"

#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

enum { CAPACITY = 125 };

typedef ck_viscous_grids_status (*solve_fn)(
    const ck_viscous_grids_config *, const double *, double *, ck_viscous_grids_stats *,
    ck_viscous_grids_observer, void *);
typedef ck_viscous_grids_status (*observe_fn)(
    const ck_viscous_grids_config *, const double *, double *, ck_viscous_grids_stats *,
    ck_viscous_grids_stage_observer, void *);
typedef int (*probe_fn)(size_t, size_t, double, size_t, const double *, size_t,
                        ck_viscous_grids_probe_result *);

static const solve_fn solvers[] = {ck_viscous_grids_solve, ck_viscous_grids_public_raw_solve,
                                   ck_viscous_grids_public_guarded_solve};
static const observe_fn observers[] = {ck_viscous_grids_solve_observed, ck_viscous_grids_public_raw_solve_observed,
                                      ck_viscous_grids_public_guarded_solve_observed};
static const probe_fn probes[] = {ck_viscous_grids_generated_probe, ck_viscous_grids_raw_probe,
                                 ck_viscous_grids_guarded_probe};

static size_t cells(ck_viscous_grids_config cfg)
{
    return cfg.n * cfg.n * (cfg.d == 3 ? cfg.n : 1);
}

static void near(double a, double b)
{
    assert(isfinite(a) && isfinite(b) && fabs(a - b) <= 8e-15);
}

static size_t move(size_t flat, size_t n, size_t axis, int offset)
{
    size_t x = flat % n;
    size_t y = (flat / n) % n;
    size_t z = flat / n / n;
    size_t *coordinate[3] = {&x, &y, &z};
    size_t *value = coordinate[axis];
    const size_t delta = offset < 0 ? n - 1 : 1;
    *value = (*value + delta) % n;
    return x + n * (y + n * z);
}

static double half_slope(size_t n, size_t axis, const double *q, size_t i)
{
    const double a = q[i] - q[move(i, n, axis, -1)];
    const double b = q[move(i, n, axis, +1)] - q[i];
    if (a > 0 && b > 0) {
        return (a < b ? a : b) / 2;
    }
    if (a < 0 && b < 0) {
        return (a > b ? a : b) / 2;
    }
    return 0;
}

static double face_flux(ck_viscous_grids_config cfg, const double *q, size_t axis, size_t i)
{
    const size_t j = move(i, cfg.n, axis, 1);
    const double left = q[i] + half_slope(cfg.n, axis, q, i);
    const double right = q[j] - half_slope(cfg.n, axis, q, j);
    const double speed = fmax(fabs(left), fabs(right));
    return (left * left + right * right) / 4 - speed * (right - left) / 2 -
           cfg.viscosity * (double)cfg.n * (q[j] - q[i]);
}

static void euler(ck_viscous_grids_config cfg, const double *q, double *out)
{
    for (size_t i = 0; i < cells(cfg); ++i) {
        double change = 0;
        for (size_t axis = 0; axis < cfg.d; ++axis) {
            change += face_flux(cfg, q, axis, i) -
                      face_flux(cfg, q, axis, move(i, cfg.n, axis, -1));
        }
        out[i] = q[i] - cfg.dt * (double)cfg.n * change;
    }
}

typedef struct {
    ck_viscous_grids_config cfg;
    const double *expected[4];
    size_t calls;
    int abort_phase;
    int raw_zero;
} trace;

static int check_stage(size_t step, int phase, const double *field, size_t count, void *context)
{
    trace *t = context;
    assert(count == cells(t->cfg));
    assert(phase == (int)t->calls && step == (size_t)(phase != CK_VISCOUS_GRIDS_INITIAL));
    ++t->calls;
    for (size_t i = 0; i < count; ++i) {
        if (t->raw_zero && phase != CK_VISCOUS_GRIDS_INITIAL) {
            assert(isnan(field[i]));
        } else {
            near(field[i], t->expected[phase][i]);
        }
    }
    return phase == t->abort_phase;
}

static void stage_cases(void)
{
    for (size_t d = 2; d <= 3; ++d) {
        for (size_t n = 1; n <= 5; ++n) {
            const ck_viscous_grids_config cfg = {d, n, 1, 1.0 / 128, 1.0 / 64, 1};
            double q[CAPACITY], first[CAPACITY], second[CAPACITY], expected[CAPACITY];
            const size_t count = cells(cfg);
            for (size_t i = 0; i < count; ++i) {
                q[i] = ((double)((i * i * 19 + i * 1009 + 37 * n) % 101) - 49.5) / 64;
            }
            euler(cfg, q, first);
            euler(cfg, first, second);
            for (size_t i = 0; i < count; ++i) {
                expected[i] = q[i] / 2 + second[i] / 2;
            }

            for (size_t provider = 0; provider < 3; ++provider) {
                double plain[CAPACITY], observed[CAPACITY], alias[CAPACITY];
                ck_viscous_grids_stats stats;
                for (size_t i = 0; i < count; ++i) {
                    plain[i] = observed[i] = NAN;
                    alias[i] = q[i];
                }
                assert(solvers[provider](&cfg, q, plain, &stats, NULL, NULL) == CK_VISCOUS_GRIDS_OK);
                assert(stats.steps == 1 && stats.rhs_evaluations == 2 && stats.time == cfg.dt);
                assert(stats.boundary_mass == 0 && stats.first_stage_flux == 0 && stats.second_stage_flux == 0);
                trace t = {cfg, {q, first, second, expected}, 0, -1, 0};
                assert(observers[provider](&cfg, q, observed, &stats, check_stage, &t) == CK_VISCOUS_GRIDS_OK);
                assert(t.calls == 4 && memcmp(plain, observed, count * sizeof(double)) == 0);
                assert(solvers[provider](&cfg, alias, alias, &stats, NULL, NULL) == CK_VISCOUS_GRIDS_OK);
                assert(memcmp(alias, plain, count * sizeof(double)) == 0);
                double drift = 0;
                for (size_t i = 0; i < count; ++i) {
                    drift += plain[i] - q[i];
                    assert(fabs(plain[i]) <= cfg.speed_bound);
                }
                assert(fabs(drift) < 1e-13);

                t.calls = 0;
                t.abort_phase = CK_VISCOUS_GRIDS_EULER2;
                assert(observers[provider](&cfg, q, observed, &stats, check_stage, &t) == CK_VISCOUS_GRIDS_ABORTED);
                assert(t.calls == 3 && memcmp(plain, observed, count * sizeof(double)) == 0);
            }
        }
    }
}

static void projected_faces(void)
{
    for (size_t d = 2; d <= 3; ++d) {
        const ck_viscous_grids_config cfg = {d, 4, 1, 1.0 / 64, 1.0 / 32, 1};
        double q[CAPACITY];
        for (size_t i = 0; i < cells(cfg); ++i) {
            q[i] = (double)(1 + (i * (i + 13)) % 79) / 128;
        }
        for (size_t axis = 0; axis < d; ++axis) {
            for (size_t i = 0; i < cells(cfg); ++i) {
                const size_t j = move(i, cfg.n, axis, 1);
                for (size_t provider = 0; provider < 3; ++provider) {
                    ck_viscous_grids_probe_result face;
                    assert(probes[provider](d, cfg.n, cfg.viscosity, axis, q, i, &face) == CK_VISCOUS_GRIDS_OK);
                    assert(face.parameter_valid);
                    near(face.flux, q[i] * q[i] / 2);
                    near(face.interface_state, (q[i] + q[j]) / 2);
                    near(face.trace_left, q[i] - half_slope(cfg.n, axis, q, i));
                    near(face.trace_right, q[i] + half_slope(cfg.n, axis, q, i));
                    const double left = face.trace_right;
                    const double right = q[j] - half_slope(cfg.n, axis, q, j);
                    const double jump = right - left;
                    const double flux_jump = (right * right - left * left) / 2;
                    const double ds = fmax(fabs(left), fabs(right)) * jump;
                    near(face.minus, (flux_jump - ds) / 2);
                    near(face.plus, (flux_jump + ds) / 2);
                    for (size_t k = 0; k < d; ++k) {
                        const double l = q[move(i, cfg.n, k, 1)] - q[move(i, cfg.n, k, -1)];
                        const double r = q[move(j, cfg.n, k, 1)] - q[move(j, cfg.n, k, -1)];
                        const double expected = k == axis ? (q[j] - q[i]) * (double)cfg.n :
                                                           (l + r) * (double)cfg.n / 4;
                        near(face.gradient[k], expected);
                    }
                    near(face.viscous_flux, cfg.viscosity * (q[j] - q[i]) * (double)cfg.n);
                }
            }
        }
    }
}

static void contracts(void)
{
    const double zero[8] = {0};
    const double positive[8] = {0.5, 0.25, 0.125, 0.375, 0.5, 0.25, 0.125, 0.375};
    for (size_t k = 0; k < 3; ++k) {
        ck_viscous_grids_stats stats;
        double out[8] = {-42};
        ck_viscous_grids_config cfg = {2, 2, 1, 0.125, 0.125, 0.5};
        assert(solvers[k](&cfg, positive, out, &stats, NULL, NULL) == CK_VISCOUS_GRIDS_OK);
        cfg.dt = nextafter(cfg.dt, INFINITY);
        out[0] = -42;
        assert(solvers[k](&cfg, positive, out, &stats, NULL, NULL) == CK_VISCOUS_GRIDS_STABILITY);
        assert(out[0] == -42);
        cfg.d = 3;
        cfg.dt = 1.0 / 12.0;
        assert(solvers[k](&cfg, positive, out, &stats, NULL, NULL) == CK_VISCOUS_GRIDS_OK);
        cfg.dt = nextafter(cfg.dt, INFINITY);
        out[0] = -42;
        assert(solvers[k](&cfg, positive, out, &stats, NULL, NULL) == CK_VISCOUS_GRIDS_STABILITY);
        assert(out[0] == -42);
        cfg.dt = NAN;
        assert(solvers[k](&cfg, positive, out, &stats, NULL, NULL) == CK_VISCOUS_GRIDS_NONFINITE);
        cfg.dt = 1.0 / 16;
        cfg.viscosity = 0;
        assert(solvers[k](&cfg, positive, out, &stats, NULL, NULL) == CK_VISCOUS_GRIDS_INVALID);
        cfg.viscosity = 0.125;
        cfg.n = SIZE_MAX;
        assert(solvers[k](&cfg, positive, out, &stats, NULL, NULL) == CK_VISCOUS_GRIDS_INVALID);
        cfg.n = 2;
        cfg.d = 1;
        assert(solvers[k](&cfg, positive, out, &stats, NULL, NULL) == CK_VISCOUS_GRIDS_INVALID);
        cfg.d = 3;
        cfg.speed_bound = 0;
        assert(solvers[k](&cfg, positive, out, &stats, NULL, NULL) == CK_VISCOUS_GRIDS_INVALID);
        assert(out[0] == -42);

        const int raw = k == 1;
        trace t = {cfg, {zero, zero, zero, zero}, 0, -1, raw};
        assert(observers[k](&cfg, zero, out, &stats, check_stage, &t) ==
               (raw ? CK_VISCOUS_GRIDS_NONFINITE : CK_VISCOUS_GRIDS_OK));
        assert(t.calls == 4 && out[0] == (raw ? -42 : 0));
        ck_viscous_grids_probe_result face;
        assert(probes[k](3, 2, cfg.viscosity, 2, zero, 7, &face) == CK_VISCOUS_GRIDS_OK);
        assert(raw ? isnan(face.minus) && isnan(face.plus) : face.minus == 0 && face.plus == 0);
    }
}

int main(void)
{
    stage_cases();
    projected_faces();
    contracts();
    return 0;
}
