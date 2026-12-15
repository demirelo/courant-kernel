#include "burgers_internal.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   DBL_MIN_EXP == -1021 && sizeof(double) == 8,
               "CK Burgers requires binary64 double");
_Static_assert(FLT_EVAL_METHOD == 0, "CK Burgers requires binary64 intermediate results");

static inline double minmod(double a, double b)
{
    const double lo = a < b ? a : b;
    const double hi = a > b ? a : b;
    return (lo > 0.0 ? lo : 0.0) + (hi < 0.0 ? hi : 0.0);
}

static inline void reconstruct(const ck_burgers_plan *p, double previous, double q, double next,
                               double *left, double *right)
{
    (void)p;
    const double offset = 0.5 * minmod(q - previous, next - q);
    *left = q - offset;
    *right = q + offset;
}

static inline double physical_flux(const ck_burgers_plan *p, double q)
{
    (void)p;
    return 0.5 * q * q;
}

static inline void fluctuations(const ck_burgers_plan *p, double left, double right,
                                double *minus, double *plus)
{
    const double speed = fmax(fabs(left), fabs(right));
    const double jump_flux = physical_flux(p, right) - physical_flux(p, left);
    const double dissipation = speed * (right - left);
    *minus = 0.5 * (jump_flux - dissipation);
    *plus = 0.5 * (jump_flux + dissipation);
}

#define BURGERS_EULER burgers_native_euler
#include "burgers_spatial.h"

ck_burgers_status burgers_create(const ck_burgers_config *cfg, ck_burgers_plan **out,
                                 burgers_euler euler)
{
    if (!out) {
        return CK_BURGERS_INVALID;
    }
    *out = NULL;
    if (!cfg || !euler || cfg->cells < 3 || (cfg->periodic != 0 && cfg->periodic != 1) ||
        cfg->cells > (SIZE_MAX - sizeof(ck_burgers_plan)) / (7 * sizeof(double))) {
        return CK_BURGERS_INVALID;
    }
    if (!isfinite(cfg->length) || !isfinite(cfg->speed_bound) ||
        !isfinite(cfg->final_time) || !isfinite(cfg->cfl)) {
        return CK_BURGERS_NONFINITE;
    }
    if (cfg->length <= 0.0 || cfg->speed_bound <= 0.0 || cfg->final_time <= 0.0 ||
        cfg->cfl <= 0.0 || cfg->cfl > 0.3) {
        return CK_BURGERS_INVALID;
    }

    const size_t n = cfg->cells;
    const double dx = cfg->length / (double)n;
    if (dx <= 0.0) {
        return CK_BURGERS_INVALID;
    }
    const double steps = fmax(1.0, ceil(((cfg->speed_bound / dx) * cfg->final_time) / cfg->cfl));
    if (!isfinite(steps) || steps >= (double)SIZE_MAX) {
        return CK_BURGERS_INVALID;
    }
    const double dt = cfg->final_time / steps;
    const double scale = dt / dx;
    if (dt <= 0.0 || scale <= 0.0 || !isfinite(scale)) {
        return CK_BURGERS_INVALID;
    }

    ck_burgers_plan *p = malloc(sizeof(*p) + 7 * n * sizeof(double));
    if (!p) {
        return CK_BURGERS_ALLOC;
    }
    p->info = (ck_burgers_info){(size_t)steps, dx, dt};
    p->n = n;
    p->periodic = cfg->periodic;
    p->speed_bound = cfg->speed_bound;
    p->scale = scale;
    p->boundary_mass = 0.0;
    p->euler = euler;
    p->left = p->storage;
    p->right = p->left + n;
    p->left_wave = p->right + n;
    p->right_wave = p->left_wave + n;
    p->stage = p->right_wave + n;
    p->work[0] = p->stage + n;
    p->work[1] = p->work[0] + n;
    *out = p;
    return CK_BURGERS_OK;
}

ck_burgers_status ck_burgers_plan_create(const ck_burgers_config *cfg, ck_burgers_plan **out)
{
    return burgers_create(cfg, out, burgers_native_euler);
}

ck_burgers_info ck_burgers_plan_info(const ck_burgers_plan *p)
{
    return p == NULL ? (ck_burgers_info){0} : p->info;
}

void ck_burgers_plan_destroy(ck_burgers_plan *p)
{
    free(p);
}

static ck_burgers_status advance(ck_burgers_plan *p, size_t steps, const double *input, double *out)
{
    if (!p || !input || !out) {
        return CK_BURGERS_INVALID;
    }
    const size_t n = p->n;
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(input[i])) {
            return CK_BURGERS_NONFINITE;
        }
        if (fabs(input[i]) > p->speed_bound) {
            return CK_BURGERS_INVALID;
        }
    }

    const double *current = input;
    double boundary_mass = 0.0;
    for (size_t step = 0; step < steps; ++step) {
        double *next = p->work[step % 2];
        const double first = p->euler(p, current, p->stage);
        const double second = p->euler(p, p->stage, next);
        boundary_mass += p->info.dt * (0.5 * first + 0.5 * second);
        for (size_t i = 0; i < n; ++i) {
            next[i] = 0.5 * current[i] + 0.5 * next[i];
        }
        current = next;
    }

    if (!isfinite(boundary_mass)) {
        return CK_BURGERS_NONFINITE;
    }
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(current[i])) {
            return CK_BURGERS_NONFINITE;
        }
    }
    memcpy(out, current, n * sizeof(*out));
    p->boundary_mass = boundary_mass;
    return CK_BURGERS_OK;
}

ck_burgers_status ck_burgers_solve(ck_burgers_plan *p, const double *input, double *out)
{
    return advance(p, p == NULL ? 0 : p->info.steps, input, out);
}

ck_burgers_status ck_burgers_step(ck_burgers_plan *p, const double *input, double *out)
{
    return advance(p, 1, input, out);
}

double ck_burgers_boundary_mass(const ck_burgers_plan *p)
{
    return p == NULL ? 0.0 : p->boundary_mass;
}
