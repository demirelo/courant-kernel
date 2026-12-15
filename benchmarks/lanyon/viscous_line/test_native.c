#include "adapter.h"
#include "viscous_line_cfl.h"

#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

typedef ck_viscous_line_status (*solve_fn)(const ck_viscous_line_config *, const double *, double *,
                                          ck_viscous_line_stats *, ck_viscous_line_observer, void *);
typedef ck_viscous_line_status (*observe_fn)(const ck_viscous_line_config *, const double *, double *,
                                            ck_viscous_line_stats *, ck_viscous_line_stage_observer, void *);
typedef void (*probe_fn)(double, double, double, double, double, double, double, double,
                         ck_viscous_line_probe_result *);

static const solve_fn solvers[] = {
    ck_viscous_line_solve, ck_viscous_line_iso_guarded_solve, ck_viscous_line_full_guarded_solve,
    ck_viscous_line_iso_raw_solve, ck_viscous_line_full_raw_solve,
};
static const observe_fn observed[] = {
    ck_viscous_line_solve_observed, ck_viscous_line_iso_guarded_solve_observed,
    ck_viscous_line_full_guarded_solve_observed, ck_viscous_line_iso_raw_solve_observed,
    ck_viscous_line_full_raw_solve_observed,
};
static const probe_fn probes[] = {
    ck_viscous_line_generated_probe, ck_viscous_line_iso_guarded_probe, ck_viscous_line_full_guarded_probe,
    ck_viscous_line_iso_raw_probe, ck_viscous_line_full_raw_probe,
};

static double slope(double previous, double center, double next)
{
    const double a = center - previous;
    const double b = next - center;
    if (a > 0.0 && b > 0.0) {
        return fmin(a, b);
    }
    if (a < 0.0 && b < 0.0) {
        return fmax(a, b);
    }
    return 0.0;
}

static void reference_euler(const ck_viscous_line_config *cfg, const double *q, double *out)
{
    double face[5];
    const size_t n = cfg->n;
    for (size_t i = 0; i < n; ++i) {
        const size_t j = (i + 1) % n;
        const double l = q[i] + slope(q[(i + n - 1) % n], q[i], q[j]) / 2.0;
        const double r = q[j] - slope(q[i], q[j], q[(j + 1) % n]) / 2.0;
        const double a = fmax(fabs(l), fabs(r));
        face[i] = ((l * l + r * r) / 2.0 - a * (r - l)) / 2.0 -
                  cfg->viscosity * (q[j] - q[i]) * (double)n;
    }
    for (size_t i = 0; i < n; ++i) {
        out[i] = q[i] - (cfg->dt * (double)n) * (face[i] - face[(i + n - 1) % n]);
    }
}

typedef struct {
    const double *reference[4];
    size_t cells, calls;
} stage_check;

static int check_stage(size_t step, int phase, const double *field, size_t cells, void *context)
{
    stage_check *record = context;
    assert(record->calls == (size_t)phase && cells == record->cells);
    assert(step == (phase == CK_VISCOUS_LINE_INITIAL ? 0 : 1));
    for (size_t i = 0; i < cells; ++i) {
        assert(fabs(field[i] - record->reference[phase][i]) <= 1e-14);
    }
    ++record->calls;
    return 0;
}

static int stop_after_second_stage(size_t step, int phase, const double *field, size_t cells, void *context)
{
    (void)step;
    (void)field;
    (void)cells;
    (void)context;
    return phase == CK_VISCOUS_LINE_EULER2;
}

static void exercise(ck_viscous_line_config cfg, const double *q, size_t providers)
{
    double s1[5], s2[5], full[5], out[5], aliased[5];
    reference_euler(&cfg, q, s1);
    reference_euler(&cfg, s1, s2);
    for (size_t i = 0; i < cfg.n; ++i) {
        full[i] = 0.5 * q[i] + 0.5 * s2[i];
    }
    for (size_t p = 0; p < providers; ++p) {
        ck_viscous_line_stats stats;
        stage_check check = {{q, s1, s2, full}, cfg.n, 0};
        assert(observed[p](&cfg, q, out, &stats, check_stage, &check) == CK_VISCOUS_LINE_OK);
        assert(check.calls == 4 && stats.steps == 1 && stats.rhs_evaluations == 2);
        assert(stats.time == cfg.dt && stats.boundary_mass == 0.0);
        assert(stats.first_stage_flux == 0.0 && stats.second_stage_flux == 0.0);
        memcpy(aliased, q, cfg.n * sizeof(*q));
        assert(solvers[p](&cfg, aliased, aliased, &stats, NULL, NULL) == CK_VISCOUS_LINE_OK);
        assert(memcmp(out, aliased, cfg.n * sizeof(*out)) == 0);
    }
}

static void test_stages(void)
{
    const size_t grids[] = {1, 2, 3, 5};
    const double signed_field[] = {0.5, -0.25, 0.125, 0.625, -0.5};
    const double pulse[] = {0.5, 0.0, 0.0, 0.0, 0.0};
    const double zero[5] = {0};
    for (size_t i = 0; i < sizeof grids / sizeof *grids; ++i) {
        const size_t n = grids[i];
        const ck_viscous_line_config cfg = {n, 1, 1.0 / (16.0 * (double)n), 1.0 / 64.0, 0.75};
        exercise(cfg, signed_field, 5);
        exercise(cfg, zero, 3);
        if (n >= 3) {
            exercise(cfg, pulse, 3);
        }
    }
}

static void test_boundary(void)
{
    const double q[] = {-0.25, 0.5};
    const double zero[] = {0, 0};
    const double sentinel[] = {7, 8};
    double out[2];
    ck_viscous_line_stats stats;
    ck_viscous_line_config cfg = {2, 1, 0.25, 0.125, 0.5};
    exercise(cfg, q, 5);
    cfg.dt = nextafter(cfg.dt, INFINITY);
    for (size_t i = 0; i < 5; ++i) {
        memcpy(out, sentinel, sizeof out);
        assert(solvers[i](&cfg, q, out, &stats, NULL, NULL) == CK_VISCOUS_LINE_STABILITY);
        assert(memcmp(out, sentinel, sizeof out) == 0);
    }

    cfg.dt = 1.0;
    cfg.speed_bound = 0.0;
    exercise(cfg, zero, 3);
    for (size_t i = 0; i < 5; ++i) {
        memcpy(out, sentinel, sizeof out);
        assert(solvers[i](&cfg, q, out, &stats, NULL, NULL) == CK_VISCOUS_LINE_INVALID);
        assert(memcmp(out, sentinel, sizeof out) == 0);
        if (i >= 3) {
            assert(solvers[i](&cfg, zero, out, &stats, NULL, NULL) == CK_VISCOUS_LINE_NONFINITE);
            assert(memcmp(out, sentinel, sizeof out) == 0);
        }
    }

    assert(ck_vl_exact_cfl(1, 0x1p+1022, 0x1p-1023, 0.0));
    assert(!ck_vl_exact_cfl(1, nextafter(0x1p+1022, INFINITY), 0x1p-1023, 0.0));
    assert(!ck_vl_exact_cfl(1, 0.5, 1.0, nextafter(0.0, INFINITY)));
    assert(ck_vl_exact_cfl(1, 0.0, DBL_MAX, DBL_MAX));
}

static void test_probes_and_rollback(void)
{
    for (size_t i = 0; i < 5; ++i) {
        ck_viscous_line_probe_result result;
        probes[i](0.125, 0.875, 1.125, -0.25, 0.0, 0.25, -0.5, 0.25, &result);
        assert(result.parameter_valid && result.trace_left == -0.125 && result.trace_right == 0.125);
        assert(result.flux == 0.0 && result.interface_state == -0.125);
        assert(result.gradient == 3.0 && result.viscous_flux == 0.375);
        assert(result.minus == -0.234375 && result.plus == 0.140625);
        probes[i](0.125, 0.875, 1.125, 0.0, 0.0, 0.0, -0.0, 0.0, &result);
        assert(i >= 3 ? (isnan(result.minus) && isnan(result.plus)) : (result.minus == 0 && result.plus == 0));
        probes[i](0.125, 0.875, 1.125, 0.0, 0.0, 0.0, 0.0, 0x1p-300, &result);
        assert(result.plus > 0 && isfinite(result.minus));
        probes[i](0.0, 0.875, 1.125, 0.0, 0.0, 0.0, 0.5, 0.5, &result);
        assert(!result.parameter_valid);

        ck_viscous_line_config cfg = {3, 1, 0.01, 0.125, 0.75};
        ck_viscous_line_stats stats;
        const double q[] = {0.5, -0.25, 0.125};
        const double sentinel[] = {7, 8, 9};
        double out[3];
        memcpy(out, sentinel, sizeof out);
        assert(observed[i](&cfg, q, out, &stats, stop_after_second_stage, NULL) == CK_VISCOUS_LINE_ABORTED);
        assert(memcmp(out, sentinel, sizeof out) == 0);
        cfg.viscosity = NAN;
        assert(solvers[i](&cfg, q, out, &stats, NULL, NULL) == CK_VISCOUS_LINE_NONFINITE);
        cfg.viscosity = 0.0;
        assert(solvers[i](&cfg, q, out, &stats, NULL, NULL) == CK_VISCOUS_LINE_INVALID);
        cfg.viscosity = 0.125;
        cfg.n = SIZE_MAX;
        assert(solvers[i](&cfg, q, out, &stats, NULL, NULL) == CK_VISCOUS_LINE_INVALID);
        assert(memcmp(out, sentinel, sizeof out) == 0);
    }
}

int main(void)
{
    test_stages();
    test_boundary();
    test_probes_and_rollback();
    return 0;
}
