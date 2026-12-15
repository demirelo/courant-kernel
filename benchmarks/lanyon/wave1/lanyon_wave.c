#define main lanyon_unused_main
#include <linear_advection_1d.c>
#undef main

#include "wave1_internal.h"

#define LA(name) linear_advection_1d_##name

typedef LA(coordinates) Point;
typedef LA(parameters) Parameters;
typedef LA(state) State;

static inline void reconstruct(const ck_wave1_plan *p, double previous, double q, double next,
                               double *left, double *right)
{
    const Point west = {-p->info.dx}, center = {0.0}, east = {p->info.dx};
    const State west_state = {previous}, center_state = {q}, east_state = {next};
    const Parameters params = {p->velocity};
    LA(minmod_reconstruction) l, r;
    LA(minmod_x_left_reconstruction)(&west, &center, &east, &west_state, &center_state,
                                     &east_state, &params, &l);
    LA(minmod_x_right_reconstruction)(&west, &center, &east, &west_state, &center_state,
                                      &east_state, &params, &r);
    *left = q + p->predictor * (l.reconstruction_f - q);
    *right = q + p->predictor * (r.reconstruction_f - q);
}

static inline void waves(const ck_wave1_plan *p, double left, double right,
                         double *left_wave, double *right_wave)
{
    if (p->velocity == 0.0) {
        *left_wave = 0.0;
        *right_wave = 0.0;
        return;
    }
    const Point west = {0.0}, east = {p->info.dx};
    const State west_state = {left}, east_state = {right};
    const Parameters params = {p->velocity};
    LA(lax_friedrichs_fluctuation) minus, plus;
    LA(lax_friedrichs_x_left_fluctuation)(&west, &east, &west_state, &east_state, &params, &minus);
    LA(lax_friedrichs_x_right_fluctuation)(&west, &east, &west_state, &east_state, &params, &plus);
    *left_wave = minus.fluctuation_f;
    *right_wave = plus.fluctuation_f;
}

static inline double cell_flux(const ck_wave1_plan *p, double left, double right)
{
    const Point west = {-0.5 * p->info.dx}, east = {0.5 * p->info.dx};
    const State west_state = {left}, east_state = {right};
    const Parameters params = {p->velocity};
    LA(flux) minus, plus;
    LA(x_flux)(&west, &params, &west_state, &minus);
    LA(x_flux)(&east, &params, &east_state, &plus);
    return plus.flux_f - minus.flux_f;
}

#define WAVE1_UPDATE wave1_upstream_update
#include "wave1_spatial.h"
