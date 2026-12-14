#define _POSIX_C_SOURCE 200809L
#include "mhd1_internal.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   DBL_MIN_EXP == -1021 && sizeof(double) == 8,
               "CK MHD1 requires binary64 double");
_Static_assert(FLT_EVAL_METHOD == 0, "CK MHD1 requires binary64 intermediate results");

enum { MAX_STEPS = 200000, MAX_RETRIES = 12, MAX_SECONDS = 3600 };

struct ck_mhd1_plan {
    ck_mhd1_config cfg;
    double dx;
    mhd1_flux_fn flux;
    mhd1_recon_fn reconstruct;
    ck_mhd1_state *faces[2];
    ck_mhd1_state *stage;
    ck_mhd1_state *work[2];
    ck_mhd1_state storage[];
};

typedef struct {
    double min_density;
    double min_pressure;
} state_bounds;

static inline double square(double x)
{
    return x * x;
}

static inline ck_mhd1_status thermodynamics(const ck_mhd1_state *state, double gamma,
                                            mhd1_properties *props)
{
    const double *q = state->u;
    for (size_t k = 0; k < CK_MHD1_FIELDS; ++k) {
        if (!isfinite(q[k])) {
            return CK_MHD1_NONFINITE;
        }
    }
    if (q[CK_MHD1_RHO] <= 0.0) {
        return CK_MHD1_NONPHYSICAL;
    }
    const double inv_rho = 1.0 / q[CK_MHD1_RHO];
    const double m_sq = square(q[CK_MHD1_MX]) + square(q[CK_MHD1_MY]) + square(q[CK_MHD1_MZ]);
    const double b_sq = square(q[CK_MHD1_BX]) + square(q[CK_MHD1_BY]) + square(q[CK_MHD1_BZ]);
    const double p = (gamma - 1.0) * (q[CK_MHD1_E] - 0.5 * (m_sq * inv_rho + b_sq));
    if (!isfinite(p)) {
        return CK_MHD1_NONFINITE;
    }
    if (p <= 0.0) {
        return CK_MHD1_NONPHYSICAL;
    }
    props->pressure = p;
    props->inv_rho = inv_rho;
    props->magnetic_sq = b_sq;
    props->speed = 0.0;
    return CK_MHD1_OK;
}

static inline ck_mhd1_status fast_speed(const ck_mhd1_state *state, double gamma,
                                        mhd1_properties *props)
{
    const double *q = state->u;
    const double a_sq = gamma * props->pressure * props->inv_rho;
    const double va_sq = props->magnetic_sq * props->inv_rho;
    const double transverse = (square(q[CK_MHD1_BY]) + square(q[CK_MHD1_BZ])) * props->inv_rho;
    const double disc = square(a_sq - va_sq) + 4.0 * a_sq * transverse;
    if (!isfinite(disc) || disc < 0.0) {
        return CK_MHD1_NONFINITE;
    }
    const double cf = sqrt(0.5 * (a_sq + va_sq + sqrt(disc)));
    props->speed = fabs(q[CK_MHD1_MX] * props->inv_rho) + cf;
    return isfinite(props->speed) && props->speed > 0.0 ? CK_MHD1_OK : CK_MHD1_NONFINITE;
}

static void native_flux(const ck_mhd1_state *state, double gamma, const mhd1_properties *p,
                        ck_mhd1_state *flux)
{
    (void)gamma;
    const double *q = state->u;
    const double x = q[CK_MHD1_MX] * p->inv_rho;
    const double y = q[CK_MHD1_MY] * p->inv_rho;
    const double z = q[CK_MHD1_MZ] * p->inv_rho;
    const double bx = q[CK_MHD1_BX], by = q[CK_MHD1_BY], bz = q[CK_MHD1_BZ];
    const double total_p = p->pressure + 0.5 * p->magnetic_sq;
    *flux = (ck_mhd1_state){{
        q[CK_MHD1_MX],
        q[CK_MHD1_MX] * x + total_p - bx*bx,
        q[CK_MHD1_MY] * x - bx*by,
        q[CK_MHD1_MZ] * x - bx*bz,
        0.0,
        by*x - bx*y,
        bz*x - bx*z,
        (q[CK_MHD1_E] + total_p)*x - bx*(bx*x + by*y + bz*z),
    }};
}

ck_mhd1_status ck_mhd1_flux_speed(const ck_mhd1_state *q, double gamma,
                                 ck_mhd1_state *flux, double *speed, double *pressure)
{
    if (!q || !flux || !speed || !pressure || !isfinite(gamma) || gamma <= 1.0) {
        return CK_MHD1_INVALID;
    }
    mhd1_properties p;
    ck_mhd1_status rc = thermodynamics(q, gamma, &p);
    if (rc == CK_MHD1_OK) {
        rc = fast_speed(q, gamma, &p);
    }
    if (rc != CK_MHD1_OK) {
        return rc;
    }
    native_flux(q, gamma, &p, flux);
    for (size_t k = 0; k < CK_MHD1_FIELDS; ++k) {
        if (!isfinite(flux->u[k])) {
            return CK_MHD1_NONFINITE;
        }
    }
    *speed = p.speed;
    *pressure = p.pressure;
    return CK_MHD1_OK;
}

void mhd1_minmod(const ck_mhd1_state *west, const ck_mhd1_state *q, const ck_mhd1_state *east,
                 double gamma, ck_mhd1_state *left, ck_mhd1_state *right)
{
    (void)gamma;
    for (size_t k = 0; k < CK_MHD1_FIELDS; ++k) {
        const double a = q->u[k] - west->u[k], b = east->u[k] - q->u[k];
        const double lo = a < b ? a : b, hi = a > b ? a : b;
        const double half = 0.5 * ((lo > 0.0 ? lo : 0.0) + (hi < 0.0 ? hi : 0.0));
        left->u[k] = q->u[k] - half;
        right->u[k] = q->u[k] + half;
    }
}

void mhd1_lf_waves(const ck_mhd1_state *left, const ck_mhd1_state *right,
                   const ck_mhd1_state *flux_left, const ck_mhd1_state *flux_right,
                   double speed, ck_mhd1_state *minus, ck_mhd1_state *plus)
{
    for (size_t k = 0; k < CK_MHD1_FIELDS; ++k) {
        const double jump_flux = flux_right->u[k] - flux_left->u[k];
        const double diffusion = speed * (right->u[k] - left->u[k]);
        minus->u[k] = 0.5 * (jump_flux - diffusion);
        plus->u[k] = 0.5 * (jump_flux + diffusion);
    }
}

static ck_mhd1_status prepare_faces(ck_mhd1_plan *p, const ck_mhd1_state *q, ck_mhd1_state *faces,
                                    double *max_speed, size_t *flattened)
{
    const size_t n = p->cfg.cells;
    const double gamma = p->cfg.gamma;
    ck_mhd1_state previous, previous_flux;
    double previous_speed = 0.0;
    *max_speed = 0.0;
    for (size_t i = 0; i < n; ++i) {
        ck_mhd1_state left, right, left_flux, right_flux;
        mhd1_properties pl, pr;
        p->reconstruct(&q[i ? i-1 : i], &q[i], &q[i+1 < n ? i+1 : i], gamma, &left, &right);
        const ck_mhd1_status left_check = thermodynamics(&left, gamma, &pl);
        const ck_mhd1_status right_check = thermodynamics(&right, gamma, &pr);
        if (left_check == CK_MHD1_NONFINITE || right_check == CK_MHD1_NONFINITE) {
            return CK_MHD1_NONFINITE;
        }
        if (left_check == CK_MHD1_NONPHYSICAL || right_check == CK_MHD1_NONPHYSICAL) {
            const ck_mhd1_status rc = thermodynamics(&q[i], gamma, &pl);
            if (rc != CK_MHD1_OK) {
                return rc;
            }
            left = q[i];
            right = q[i];
            pr = pl;
            ++*flattened;
        }
        if (fast_speed(&left, gamma, &pl) != CK_MHD1_OK ||
            fast_speed(&right, gamma, &pr) != CK_MHD1_OK) {
            return CK_MHD1_NONFINITE;
        }
        p->flux(&left, gamma, &pl, &left_flux);
        p->flux(&right, gamma, &pr, &right_flux);
        *max_speed = fmax(*max_speed, fmax(pl.speed, pr.speed));
        if (i == 0) {
            faces[0] = left_flux;
        } else {
            ck_mhd1_state minus, plus;
            mhd1_lf_waves(&previous, &left, &previous_flux, &left_flux,
                          fmax(previous_speed, pl.speed), &minus, &plus);
            for (size_t k = 0; k < CK_MHD1_FIELDS; ++k) {
                faces[i].u[k] = previous_flux.u[k] + minus.u[k];
            }
        }
        previous = right;
        previous_flux = right_flux;
        previous_speed = pr.speed;
    }
    faces[n] = previous_flux;
    return CK_MHD1_OK;
}

static ck_mhd1_status measure(const ck_mhd1_state *q, double gamma, state_bounds *bounds)
{
    mhd1_properties properties;
    const ck_mhd1_status rc = thermodynamics(q, gamma, &properties);
    if (rc == CK_MHD1_OK) {
        bounds->min_density = fmin(bounds->min_density, q->u[CK_MHD1_RHO]);
        bounds->min_pressure = fmin(bounds->min_pressure, properties.pressure);
    }
    return rc;
}

static ck_mhd1_status update_stage(const ck_mhd1_plan *p, const ck_mhd1_state *q,
                                   const ck_mhd1_state *faces, const ck_mhd1_state *starting,
                                   double scale, ck_mhd1_state *out, state_bounds *bounds)
{
    for (size_t i = 0; i < p->cfg.cells; ++i) {
        ck_mhd1_state euler;
        for (size_t k = 0; k < CK_MHD1_FIELDS; ++k) {
            euler.u[k] = q[i].u[k] - scale * (faces[i+1].u[k] - faces[i].u[k]);
        }
        const ck_mhd1_status rc = measure(&euler, p->cfg.gamma, bounds);
        if (rc != CK_MHD1_OK) {
            return rc;
        }
        if (starting) {
            for (size_t k = 0; k < CK_MHD1_FIELDS; ++k) {
                euler.u[k] = 0.5 * starting[i].u[k] + 0.5 * euler.u[k];
            }
            const ck_mhd1_status final_rc = measure(&euler, p->cfg.gamma, bounds);
            if (final_rc != CK_MHD1_OK) {
                return final_rc;
            }
        }
        out[i] = euler;
    }
    return CK_MHD1_OK;
}

ck_mhd1_status mhd1_create(const ck_mhd1_config *cfg, ck_mhd1_plan **out,
                           mhd1_flux_fn flux, mhd1_recon_fn reconstruct)
{
    if (!out) {
        return CK_MHD1_INVALID;
    }
    *out = NULL;
    if (!cfg || !flux || !reconstruct || cfg->cells < 3 ||
        cfg->cells > (SIZE_MAX - sizeof(ck_mhd1_plan)) / (6 * sizeof(ck_mhd1_state)) ||
        !isfinite(cfg->length) || !isfinite(cfg->gamma) || !isfinite(cfg->final_time) ||
        cfg->length <= 0.0 || cfg->gamma <= 1.0 || cfg->final_time <= 0.0) {
        return CK_MHD1_INVALID;
    }
    const size_t n = cfg->cells;
    const double dx = cfg->length / (double)n;
    if (dx <= 0.0) {
        return CK_MHD1_INVALID;
    }
    ck_mhd1_plan *p = malloc(sizeof(*p) + (5*n + 2) * sizeof(ck_mhd1_state));
    if (!p) {
        return CK_MHD1_ALLOC;
    }
    p->cfg = *cfg;
    p->dx = dx;
    p->flux = flux;
    p->reconstruct = reconstruct;
    p->faces[0] = p->storage;
    p->faces[1] = p->faces[0] + n + 1;
    p->stage = p->faces[1] + n + 1;
    p->work[0] = p->stage + n;
    p->work[1] = p->work[0] + n;
    *out = p;
    return CK_MHD1_OK;
}

ck_mhd1_status ck_mhd1_plan_create(const ck_mhd1_config *cfg, ck_mhd1_plan **out)
{
    return mhd1_create(cfg, out, native_flux, mhd1_minmod);
}

void ck_mhd1_plan_destroy(ck_mhd1_plan *p)
{
    free(p);
}

static inline double clock_seconds(void)
{
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) {
        return NAN;
    }
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static ck_mhd1_status step(ck_mhd1_plan *p, const ck_mhd1_state *q, ck_mhd1_state *next,
                            ck_mhd1_report *report)
{
    const size_t n = p->cfg.cells;
    double speed0, speed1;
    ck_mhd1_status rc = prepare_faces(p, q, p->faces[0], &speed0, &report->flattened);
    if (rc != CK_MHD1_OK) {
        return rc;
    }
    const double remains = p->cfg.final_time - report->reached_time;
    double dt = fmin(0.35 * p->dx / speed0, remains);
    for (unsigned attempt = 0; attempt <= MAX_RETRIES; ++attempt) {
        state_bounds bounds = {INFINITY, INFINITY};
        const double scale = dt / p->dx;
        if (dt <= 0.0 || report->reached_time + dt == report->reached_time || !isfinite(scale)) {
            return CK_MHD1_LIMIT;
        }
        rc = update_stage(p, q, p->faces[0], NULL, scale, p->stage, &bounds);
        if (rc == CK_MHD1_OK) {
            rc = prepare_faces(p, p->stage, p->faces[1], &speed1, &report->flattened);
        }
        double cfl = 0.0;
        if (rc == CK_MHD1_OK) {
            cfl = scale * fmax(speed0, speed1);
            if (!isfinite(cfl)) {
                return CK_MHD1_NONFINITE;
            }
            rc = cfl > 0.45 ? CK_MHD1_NONPHYSICAL :
                 update_stage(p, p->stage, p->faces[1], q, scale, next, &bounds);
        }
        if (rc == CK_MHD1_OK) {
            for (size_t k = 0; k < CK_MHD1_FIELDS; ++k) {
                const double a = p->faces[0][0].u[k] - p->faces[0][n].u[k];
                const double b = p->faces[1][0].u[k] - p->faces[1][n].u[k];
                report->boundary_change.u[k] += dt * (0.5 * a + 0.5 * b);
            }
            report->min_density = fmin(report->min_density, bounds.min_density);
            report->min_pressure = fmin(report->min_pressure, bounds.min_pressure);
            report->max_accepted_cfl = fmax(report->max_accepted_cfl, cfl);
            report->reached_time = dt == remains ? p->cfg.final_time : report->reached_time + dt;
            ++report->steps;
            return CK_MHD1_OK;
        }
        if (rc != CK_MHD1_NONPHYSICAL) {
            return rc;
        }
        if (attempt < MAX_RETRIES) {
            ++report->retries;
            dt *= 0.5;
        }
    }
    return CK_MHD1_LIMIT;
}

ck_mhd1_status ck_mhd1_solve(ck_mhd1_plan *p, const ck_mhd1_state *input,
                            ck_mhd1_state *out, ck_mhd1_report *report)
{
    if (!p || !input || !out || !report) {
        return CK_MHD1_INVALID;
    }
    *report = (ck_mhd1_report){.min_density = INFINITY, .min_pressure = INFINITY};
    state_bounds initial = {INFINITY, INFINITY};
    for (size_t i = 0; i < p->cfg.cells; ++i) {
        const ck_mhd1_status rc = measure(&input[i], p->cfg.gamma, &initial);
        if (rc != CK_MHD1_OK) {
            return rc;
        }
        if (input[i].u[CK_MHD1_BX] != input[0].u[CK_MHD1_BX]) {
            return CK_MHD1_INVALID;
        }
    }
    report->min_density = initial.min_density;
    report->min_pressure = initial.min_pressure;
    const double start = clock_seconds();
    if (!isfinite(start)) {
        return CK_MHD1_LIMIT;
    }
    const ck_mhd1_state *q = input;
    while (report->reached_time < p->cfg.final_time) {
        const double now = clock_seconds();
        if (report->steps == MAX_STEPS || !isfinite(now) || now - start > MAX_SECONDS) {
            return CK_MHD1_LIMIT;
        }
        ck_mhd1_state *next = p->work[report->steps % 2];
        const ck_mhd1_status rc = step(p, q, next, report);
        if (rc != CK_MHD1_OK) {
            return rc;
        }
        q = next;
    }
    memcpy(out, q, p->cfg.cells * sizeof(*out));
    return CK_MHD1_OK;
}
