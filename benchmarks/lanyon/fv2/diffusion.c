#define main lanyon_diffusion_unused_main
#include <advection_diffusion_full_2d.c>
#undef main

#include "fv2_internal.h"

#define LA(name) advection_diffusion_full_2d_##name

typedef LA(coordinates) Point;
typedef LA(parameters) Parameters;
typedef LA(state) State;

int lanyon_accepts_y_only(double D)
{
    const Parameters params = {0.0, 0.0, 0.0, 0.0, 0.0, D};
    return LA(parameters_valid)(&params);
}

static inline double fv2_diffusive_face(const ck_fv2_plan *p, double lower, double upper)
{
    const double h = p->info.dx;
    const Point bl = {-h, 0.0}, br = {h, 0.0}, tl = {-h, h}, tr = {h, h};
    const Point b = {0.0, 0.0}, t = {0.0, h};
    const State bottom = {lower}, top = {upper};
    const Parameters params = {0.0, 0.0, 0.0, 0.0, 0.0, p->diffusivity};
    LA(centered_diffusion_interface_state) avg;
    LA(centered_diffusion_interface_gradient) grad;
    /* Dyx=0. Transverse placeholders avoid an unused gradient and do not
     * affect the y flux; the two normal cells enter with their real data. */
    LA(centered_diffusion_y_interface_state)(&b, &t, &bottom, &top, &params, &avg);
    LA(centered_diffusion_y_interface_gradient)(&bl, &br, &tl, &tr, &bottom, &bottom,
                                                &top, &top, &b, &t, &bottom, &top,
                                                &params, &grad);
    const State state = {avg.interface_f};
    LA(gradient) gradient = {grad.interface_f_x, grad.interface_f_y};
    LA(diffusive_flux) flux;
    LA(y_diffusive_flux)(&b, &params, &state, &gradient, &flux);
    return flux.diffusive_flux_f;
}

#define FV2_DIFFUSION fv2_lanyon_diffusion
#include "fv2_diffusion.h"
