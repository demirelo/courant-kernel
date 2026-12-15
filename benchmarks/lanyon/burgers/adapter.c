#define main lanyon_unused_main
#include <inviscid_burgers_1d.c>
#undef main

#include "burgers_internal.h"

#define LA(name) inviscid_burgers_1d_##name

typedef LA(coordinates) Point;
typedef LA(state) State;

static inline void reconstruct(const ck_burgers_plan *p, double previous, double q, double next,
                               double *left, double *right)
{
    const Point west = {-p->info.dx}, center = {0.0}, east = {p->info.dx};
    const State west_state = {previous}, center_state = {q}, east_state = {next};
    LA(minmod_reconstruction) l, r;
    LA(minmod_x_left_reconstruction)(&west, &center, &east, &west_state, &center_state,
                                     &east_state, NULL, &l);
    LA(minmod_x_right_reconstruction)(&west, &center, &east, &west_state, &center_state,
                                      &east_state, NULL, &r);
    *left = l.reconstruction_f;
    *right = r.reconstruction_f;
}

static inline double physical_flux(const ck_burgers_plan *p, double q)
{
    (void)p;
    const Point origin = {0.0};
    const State state = {q};
    LA(flux) flux;
    LA(x_flux)(&origin, NULL, &state, &flux);
    return flux.flux_f;
}

static inline void fluctuations(const ck_burgers_plan *p, double left, double right,
                                double *minus, double *plus)
{
    if (left == 0.0 && right == 0.0) {
        /* The generated formulas divide by max(abs(left), abs(right)). */
        *minus = 0.0;
        *plus = 0.0;
        return;
    }
    const Point west = {0.0}, east = {p->info.dx};
    const State west_state = {left}, east_state = {right};
    LA(lax_friedrichs_fluctuation) l, r;
    LA(lax_friedrichs_x_left_fluctuation)(&west, &east, &west_state, &east_state, NULL, &l);
    LA(lax_friedrichs_x_right_fluctuation)(&west, &east, &west_state, &east_state, NULL, &r);
    *minus = l.fluctuation_f;
    *plus = r.fluctuation_f;
}

#define BURGERS_EULER burgers_lanyon_euler
#include "burgers_spatial.h"
