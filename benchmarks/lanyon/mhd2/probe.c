#include "../../../solver/mhd2_flux.h"
#include "../../../solver/mhd2_pinned.inc"

static inline ck_mhd2_state mhd2_probe_fluctuation(hyperbolic_ideal_mhd_2d_lax_friedrichs_fluctuation f)
{
    return (ck_mhd2_state){{f.fluctuation_rho, f.fluctuation_momx, f.fluctuation_momy,
                            f.fluctuation_momz, f.fluctuation_Bx, f.fluctuation_By,
                            f.fluctuation_Bz, f.fluctuation_energy, f.fluctuation_psi}};
}

void mhd2_probe(const ck_mhd2_state *q, int axis, ck_mhd2_state *out, double *speeds)
{
    const bool y = axis != 0;
    const hyperbolic_ideal_mhd_2d_state a = mhd2_upstream_state(q);
    const hyperbolic_ideal_mhd_2d_state b = mhd2_upstream_state(q + 1);
    const hyperbolic_ideal_mhd_2d_coordinates *p = &mhd2_upstream_point;
    const hyperbolic_ideal_mhd_2d_parameters *params = &mhd2_upstream_parameters;
    const hyperbolic_ideal_mhd_2d_parameters requested = {MHD2_GAMMA, MHD2_CH};
    hyperbolic_ideal_mhd_2d_lax_friedrichs_speed_family upstream;
    hyperbolic_ideal_mhd_2d_lax_friedrichs_fluctuation minus, plus;
    if (y) {
        hyperbolic_ideal_mhd_2d_lax_friedrichs_y_speed_family(p, p, &a, &b, params, &upstream);
        hyperbolic_ideal_mhd_2d_lax_friedrichs_y_left_fluctuation(p, p, &a, &b, params, &minus);
        hyperbolic_ideal_mhd_2d_lax_friedrichs_y_right_fluctuation(p, p, &a, &b, params, &plus);
    } else {
        hyperbolic_ideal_mhd_2d_lax_friedrichs_x_speed_family(p, p, &a, &b, params, &upstream);
        hyperbolic_ideal_mhd_2d_lax_friedrichs_x_left_fluctuation(p, p, &a, &b, params, &minus);
        hyperbolic_ideal_mhd_2d_lax_friedrichs_x_right_fluctuation(p, p, &a, &b, params, &plus);
    }
    for (size_t k = 0; k < 2; ++k) {
        const mhd2_primitive v = mhd2_primitives(q + k);
        out[k] = mhd2_native_flux(q + k, y, v);
        out[k + 2] = mhd2_pinned_flux(q + k, y, v);
        speeds[k] = mhd2_standard_speed(q + k, y, v);
    }
    out[4] = mhd2_probe_fluctuation(minus);
    out[5] = mhd2_probe_fluctuation(plus);
    mhd2_native_traces(q, q + 1, q + 2, y, out + 6, out + 7);
    mhd2_pinned_traces(q, q + 1, q + 2, y, out + 8, out + 9);
    speeds[2] = upstream.speed1;
    speeds[3] = upstream.speed2;
    speeds[4] = hyperbolic_ideal_mhd_2d_parameters_valid(params) ? 1.0 : 0.0;
    speeds[5] = hyperbolic_ideal_mhd_2d_parameters_valid(&requested) ? 1.0 : 0.0;
}
