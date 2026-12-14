/* Local driver for unmodified Lanyon component functions. */
#include "fv1_internal.h"

typedef LA(coordinates) Point;
typedef LA(parameters) Parameters;
typedef LA(state) State;

static inline Parameters fv1_parameters(const ck_fv1_plan *p)
{
#if FV1_DIFFUSION
    return (Parameters){p->velocity, p->diffusivity};
#else
    return (Parameters){p->velocity};
#endif
}

static inline void fv1_reconstruct(const ck_fv1_plan *p, double previous, double q, double next,
                                   double *left, double *right)
{
    const Point west = {-p->info.dx}, center = {0.0}, east = {p->info.dx};
    const State west_state = {previous}, center_state = {q}, east_state = {next};
    const Parameters params = fv1_parameters(p);
    LA(minmod_reconstruction) from_left, from_right;
    LA(minmod_x_left_reconstruction)(&west, &center, &east, &west_state, &center_state,
                                     &east_state, &params, &from_left);
    LA(minmod_x_right_reconstruction)(&west, &center, &east, &west_state, &center_state,
                                      &east_state, &params, &from_right);
    *left = from_left.reconstruction_f;
    *right = from_right.reconstruction_f;
}

static inline void fv1_waves(const ck_fv1_plan *p, double left, double right,
                              double *left_wave, double *right_wave)
{
    /* The generated formulas divide by abs(a). At a = 0, both waves are zero. */
    if (p->velocity == 0.0) {
        *left_wave = 0.0;
        *right_wave = 0.0;
        return;
    }
    const Point west = {0.0}, east = {p->info.dx};
    const State west_state = {left}, east_state = {right};
    const Parameters params = fv1_parameters(p);
    LA(lax_friedrichs_fluctuation) left_fluctuation, right_fluctuation;
    LA(lax_friedrichs_x_left_fluctuation)(&west, &east, &west_state, &east_state,
                                         &params, &left_fluctuation);
    LA(lax_friedrichs_x_right_fluctuation)(&west, &east, &west_state, &east_state,
                                          &params, &right_fluctuation);
    *left_wave = left_fluctuation.fluctuation_f;
    *right_wave = right_fluctuation.fluctuation_f;
}

static inline double fv1_cell_flux(const ck_fv1_plan *p, double left, double right)
{
    const Point west = {-0.5 * p->info.dx}, east = {0.5 * p->info.dx};
    const State west_state = {left}, east_state = {right};
    const Parameters params = fv1_parameters(p);
    LA(flux) west_flux, east_flux;
    LA(x_flux)(&west, &params, &west_state, &west_flux);
    LA(x_flux)(&east, &params, &east_state, &east_flux);
    return east_flux.flux_f - west_flux.flux_f;
}

static inline double fv1_diffusion(const ck_fv1_plan *p, double left, double right)
{
#if FV1_DIFFUSION
    const Point west = {0.0}, east = {p->info.dx};
    const State west_state = {left}, east_state = {right};
    const Parameters params = fv1_parameters(p);
    LA(centered_diffusion_interface_state) avg;
    LA(centered_diffusion_interface_gradient) gradient;
    LA(centered_diffusion_x_interface_state)(&west, &east, &west_state, &east_state,
                                             &params, &avg);
    LA(centered_diffusion_x_interface_gradient)(&west, &east, &west_state, &east_state,
                                                &params, &gradient);
    const State center = {avg.interface_f};
    LA(gradient) g = {gradient.interface_f_x};
    LA(diffusive_flux) flux;
    LA(x_diffusive_flux)(&west, &params, &center, &g, &flux);
    return flux.diffusive_flux_f;
#else
    (void)p;
    (void)left;
    (void)right;
    return 0.0;
#endif
}

#include "fv1_spatial.h"
