/* The adapter invokes the public flux at its permitted unit cleaning speed.
 * The shared caller scales only the psi flux to the local GLM speed. */
#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-variable"
#pragma clang diagnostic ignored "-Wunused-parameter"
#pragma clang diagnostic ignored "-Wunused-function"
#pragma clang diagnostic ignored "-Wstrict-prototypes"
#pragma clang diagnostic ignored "-Wreturn-type"
#endif
#define main mhd2_upstream_unused_main
#include <hyperbolic_ideal_mhd_2d.c>
#undef main
#if defined(__clang__)
#pragma clang diagnostic pop
#endif

static const hyperbolic_ideal_mhd_2d_coordinates mhd2_upstream_point = {0.0, 0.0};
static const hyperbolic_ideal_mhd_2d_parameters mhd2_upstream_parameters = {MHD2_GAMMA, 1.0};

static inline hyperbolic_ideal_mhd_2d_state mhd2_upstream_state(const ck_mhd2_state *q)
{
    return (hyperbolic_ideal_mhd_2d_state){q->q[0], q->q[1], q->q[2], q->q[3], q->q[4],
                                           q->q[5], q->q[6], q->q[7], q->q[8]};
}

static inline ck_mhd2_state mhd2_pinned_flux(const ck_mhd2_state *q, bool y, mhd2_primitive v)
{
    (void)v;
    const hyperbolic_ideal_mhd_2d_state u = mhd2_upstream_state(q);
    hyperbolic_ideal_mhd_2d_flux f;
    if (y) {
        hyperbolic_ideal_mhd_2d_y_flux(&mhd2_upstream_point, &mhd2_upstream_parameters, &u, &f);
    } else {
        hyperbolic_ideal_mhd_2d_x_flux(&mhd2_upstream_point, &mhd2_upstream_parameters, &u, &f);
    }
    return (ck_mhd2_state){{f.flux_rho, f.flux_momx, f.flux_momy, f.flux_momz, f.flux_Bx,
                            f.flux_By, f.flux_Bz, f.flux_energy, f.flux_psi}};
}

static inline ck_mhd2_state mhd2_upstream_trace(hyperbolic_ideal_mhd_2d_minmod_reconstruction q)
{
    return (ck_mhd2_state){{q.reconstruction_rho, q.reconstruction_momx, q.reconstruction_momy,
                            q.reconstruction_momz, q.reconstruction_Bx, q.reconstruction_By,
                            q.reconstruction_Bz, q.reconstruction_energy, q.reconstruction_psi}};
}

static inline void mhd2_pinned_traces(const ck_mhd2_state *left, const ck_mhd2_state *center,
                                     const ck_mhd2_state *right, bool y, ck_mhd2_state *lo,
                                     ck_mhd2_state *hi)
{
    const hyperbolic_ideal_mhd_2d_state a = mhd2_upstream_state(left);
    const hyperbolic_ideal_mhd_2d_state b = mhd2_upstream_state(center);
    const hyperbolic_ideal_mhd_2d_state c = mhd2_upstream_state(right);
    const hyperbolic_ideal_mhd_2d_coordinates *p = &mhd2_upstream_point;
    const hyperbolic_ideal_mhd_2d_parameters *params = &mhd2_upstream_parameters;
    hyperbolic_ideal_mhd_2d_minmod_reconstruction low, high;
    if (y) {
        hyperbolic_ideal_mhd_2d_minmod_y_left_reconstruction(p, p, p, &a, &b, &c, params, &low);
        hyperbolic_ideal_mhd_2d_minmod_y_right_reconstruction(p, p, p, &a, &b, &c, params, &high);
    } else {
        hyperbolic_ideal_mhd_2d_minmod_x_left_reconstruction(p, p, p, &a, &b, &c, params, &low);
        hyperbolic_ideal_mhd_2d_minmod_x_right_reconstruction(p, p, p, &a, &b, &c, params, &high);
    }
    *lo = mhd2_upstream_trace(low);
    *hi = mhd2_upstream_trace(high);
}
