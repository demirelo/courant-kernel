#include "mhd1_internal.h"

#include <math.h>

#define main lanyon_unused_main
#include <ideal_mhd_1d.c>
#undef main

static ideal_mhd_1d_state to_pinned(const ck_mhd1_state *s)
{
    const double *u = s->u;
    return (ideal_mhd_1d_state){u[0], u[1], u[2], u[3], u[4], u[5], u[6], u[7]};
}

static void pinned_flux(const ck_mhd1_state *s, double gamma, const mhd1_properties *props,
                        ck_mhd1_state *out)
{
    (void)props;
    const ideal_mhd_1d_state state = to_pinned(s);
    const ideal_mhd_1d_coordinates x = {0.0};
    const ideal_mhd_1d_parameters p = {gamma};
    ideal_mhd_1d_flux f;
    ideal_mhd_1d_x_flux(&x, &p, &state, &f);
    *out = (ck_mhd1_state){{f.flux_rho, f.flux_momx, f.flux_momy, f.flux_momz,
                            f.flux_Bx, f.flux_By, f.flux_Bz, f.flux_energy}};
}

static ck_mhd1_state from_reconstruction(const ideal_mhd_1d_minmod_reconstruction *s)
{
    return (ck_mhd1_state){{s->reconstruction_rho, s->reconstruction_momx,
                            s->reconstruction_momy, s->reconstruction_momz,
                            s->reconstruction_Bx, s->reconstruction_By,
                            s->reconstruction_Bz, s->reconstruction_energy}};
}

void mhd1_pinned_reconstruction(const ck_mhd1_state *west, const ck_mhd1_state *cell,
                                 const ck_mhd1_state *east, double gamma,
                                 ck_mhd1_state *left, ck_mhd1_state *right)
{
    const ideal_mhd_1d_state a = to_pinned(west), b = to_pinned(cell), c = to_pinned(east);
    const ideal_mhd_1d_coordinates x0 = {-1.0}, x1 = {0.0}, x2 = {1.0};
    const ideal_mhd_1d_parameters p = {gamma};
    ideal_mhd_1d_minmod_reconstruction lo, hi;
    ideal_mhd_1d_minmod_x_left_reconstruction(&x0, &x1, &x2, &a, &b, &c, &p, &lo);
    ideal_mhd_1d_minmod_x_right_reconstruction(&x0, &x1, &x2, &a, &b, &c, &p, &hi);
    *left = from_reconstruction(&lo);
    *right = from_reconstruction(&hi);
}

ck_mhd1_status mhd1_flux_limiter_create(const ck_mhd1_config *cfg, ck_mhd1_plan **out)
{
    return mhd1_create(cfg, out, pinned_flux, mhd1_pinned_reconstruction);
}

void mhd1_pinned_state_probe(const ck_mhd1_state *s, double gamma, ck_mhd1_state *out,
                             double *speed)
{
    const ideal_mhd_1d_state state = to_pinned(s);
    const ideal_mhd_1d_coordinates x = {0.0};
    const ideal_mhd_1d_parameters p = {gamma};
    ideal_mhd_1d_wavespeed waves;
    ideal_mhd_1d_x_wavespeed(&x, &p, &state, &waves);
    *speed = isfinite(waves.mu1) && isfinite(waves.mu8) ?
             fmax(fabs(waves.mu1), fabs(waves.mu8)) : NAN;
    pinned_flux(s, gamma, NULL, out);
}

static ck_mhd1_state from_fluctuation(const ideal_mhd_1d_lax_friedrichs_fluctuation *w)
{
    return (ck_mhd1_state){{w->fluctuation_rho, w->fluctuation_momx, w->fluctuation_momy,
                            w->fluctuation_momz, w->fluctuation_Bx, w->fluctuation_By,
                            w->fluctuation_Bz, w->fluctuation_energy}};
}

void mhd1_pinned_interface_probe(const ck_mhd1_state *left, const ck_mhd1_state *right,
                                 double gamma, double *speed, ck_mhd1_state *minus,
                                 ck_mhd1_state *plus)
{
    const ideal_mhd_1d_state l = to_pinned(left), r = to_pinned(right);
    const ideal_mhd_1d_coordinates x = {0.0};
    const ideal_mhd_1d_parameters p = {gamma};
    ideal_mhd_1d_lax_friedrichs_speed_family s;
    ideal_mhd_1d_lax_friedrichs_fluctuation wl, wr;
    ideal_mhd_1d_lax_friedrichs_x_speed_family(&x, &x, &l, &r, &p, &s);
    ideal_mhd_1d_lax_friedrichs_x_left_fluctuation(&x, &x, &l, &r, &p, &wl);
    ideal_mhd_1d_lax_friedrichs_x_right_fluctuation(&x, &x, &l, &r, &p, &wr);
    *speed = isfinite(s.speed1) && isfinite(s.speed2) ? fmax(fabs(s.speed1), fabs(s.speed2)) : NAN;
    *minus = from_fluctuation(&wl);
    *plus = from_fluctuation(&wr);
}
