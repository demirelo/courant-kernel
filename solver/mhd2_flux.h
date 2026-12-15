#ifndef CK_MHD2_FLUX_H
#define CK_MHD2_FLUX_H

#include "mhd2.h"

#include <math.h>
#include <stdbool.h>

#define MHD2_GAMMA (5.0 / 3.0)
#define MHD2_CH 3.0

typedef struct { double inverse_density, b2, pressure; } mhd2_primitive;

static inline mhd2_primitive mhd2_primitives(const ck_mhd2_state *u)
{
    const double r = 1.0 / u->q[CK_MHD2_RHO];
    const double mx = u->q[CK_MHD2_MX], my = u->q[CK_MHD2_MY], mz = u->q[CK_MHD2_MZ];
    const double bx = u->q[CK_MHD2_BX], by = u->q[CK_MHD2_BY], bz = u->q[CK_MHD2_BZ];
    const double m2 = (mx * mx + my * my) + mz * mz;
    const double b2 = (bx * bx + by * by) + bz * bz;
    const double p = (MHD2_GAMMA - 1.0) * (u->q[CK_MHD2_ENERGY] - (0.5 * (m2 * r) + 0.5 * b2));
    return (mhd2_primitive){r, b2, p};
}

static inline bool mhd2_represents_finite(const ck_mhd2_state *u, mhd2_primitive v)
{
    /* Pressure uses all components except psi. Check density explicitly
     * because the inverse of an infinite density can be zero. */
    return isfinite(v.pressure) && isfinite(u->q[CK_MHD2_RHO]) && isfinite(u->q[CK_MHD2_PSI]);
}

static inline bool mhd2_positive(const ck_mhd2_state *u, mhd2_primitive v)
{
    return u->q[CK_MHD2_RHO] > 0.0 && v.pressure > 0.0;
}

static inline ck_mhd2_state mhd2_native_flux(const ck_mhd2_state *q, bool y, mhd2_primitive v)
{
    const double mx = q->q[CK_MHD2_MX], my = q->q[CK_MHD2_MY], mz = q->q[CK_MHD2_MZ];
    const double bx = q->q[CK_MHD2_BX], by = q->q[CK_MHD2_BY], bz = q->q[CK_MHD2_BZ];
    const double ux = mx * v.inverse_density, uy = my * v.inverse_density, uz = mz * v.inverse_density;
    const double mn = y ? my : mx, bn = y ? by : bx, un = y ? uy : ux;
    const double total_pressure = v.pressure + 0.5 * v.b2;
    const double udotb = (bx * ux + by * uy) + bz * uz;
    ck_mhd2_state f = {{mn, mx * un - bn * bx, my * un - bn * by, mz * un - bn * bz,
                       bx * un - bn * ux, by * un - bn * uy, bz * un - bn * uz,
                       (q->q[CK_MHD2_ENERGY] + total_pressure) * un - bn * udotb, bn}};
    f.q[y ? CK_MHD2_MY : CK_MHD2_MX] += total_pressure;
    f.q[y ? CK_MHD2_BY : CK_MHD2_BX] = q->q[CK_MHD2_PSI];
    return f;
}

static inline double mhd2_standard_speed(const ck_mhd2_state *q, bool y, mhd2_primitive v)
{
    const double bt = q->q[y ? CK_MHD2_BX : CK_MHD2_BY];
    const double bz = q->q[CK_MHD2_BZ];
    const double mn = q->q[y ? CK_MHD2_MY : CK_MHD2_MX];
    const double a2 = MHD2_GAMMA * v.pressure * v.inverse_density;
    const double va2 = v.b2 * v.inverse_density;
    const double delta = a2 - va2;
    const double transverse = (bt * bt + bz * bz) * v.inverse_density;
    const double discriminant = delta * delta + (4.0 * a2) * transverse;
    const double fast = sqrt(0.5 * ((a2 + va2) + sqrt(discriminant)));
    const double speed = fabs(mn * v.inverse_density) + fast;
    return isfinite(speed) ? fmax(MHD2_CH, speed) : speed;
}

static inline void mhd2_native_traces(const ck_mhd2_state *left, const ck_mhd2_state *center,
                                     const ck_mhd2_state *right, bool y, ck_mhd2_state *lo,
                                     ck_mhd2_state *hi)
{
    (void)y;
    for (size_t m = 0; m < CK_MHD2_COMPONENTS; ++m) {
        const double value = center->q[m];
        const double a = value - left->q[m], b = right->q[m] - value;
        const double half = 0.5 * (fmax(0.0, fmin(a, b)) + fmin(0.0, fmax(a, b)));
        lo->q[m] = value - half;
        hi->q[m] = value + half;
    }
}

#endif
