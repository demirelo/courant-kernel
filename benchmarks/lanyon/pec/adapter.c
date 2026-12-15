#include "../../../solver/pec_internal.h"

#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-variable"
#pragma clang diagnostic ignored "-Wunused-parameter"
#pragma clang diagnostic ignored "-Wunused-function"
#pragma clang diagnostic ignored "-Wstrict-prototypes"
#pragma clang diagnostic ignored "-Wreturn-type"
#endif
#define main pec_upstream_unused_main
#include <hyperbolic_maxwell_2d.c>
#undef main
#if defined(__clang__)
#pragma clang diagnostic pop
#endif

static const hyperbolic_maxwell_2d_coordinates pec_point = {0.0, 0.0};
static const hyperbolic_maxwell_2d_parameters pec_parameters = {1.0, 1.0, 1.0};

static inline hyperbolic_maxwell_2d_state pec_upstream_state(ck_pec_state q)
{
    return (hyperbolic_maxwell_2d_state){q.v[0], q.v[1], q.v[2], q.v[3],
                                         q.v[4], q.v[5], q.v[6], q.v[7]};
}

static inline ck_pec_state pec_upstream_trace(hyperbolic_maxwell_2d_minmod_reconstruction q)
{
    return (ck_pec_state){{q.reconstruction_Ex, q.reconstruction_Ey, q.reconstruction_Ez,
                           q.reconstruction_Bx, q.reconstruction_By, q.reconstruction_Bz,
                           q.reconstruction_phi, q.reconstruction_psi}};
}

static inline void pec_upstream_reconstruct(enum pec_axis axis, ck_pec_state before,
                                            ck_pec_state center, ck_pec_state after,
                                            ck_pec_state *left, ck_pec_state *right)
{
    const hyperbolic_maxwell_2d_state a = pec_upstream_state(pec_characteristics(axis, before));
    const hyperbolic_maxwell_2d_state b = pec_upstream_state(pec_characteristics(axis, center));
    const hyperbolic_maxwell_2d_state c = pec_upstream_state(pec_characteristics(axis, after));
    hyperbolic_maxwell_2d_minmod_reconstruction lo, hi;
    if (axis == PEC_X) {
        hyperbolic_maxwell_2d_minmod_x_left_reconstruction(&pec_point, &pec_point, &pec_point,
                                                          &a, &b, &c, &pec_parameters, &lo);
        hyperbolic_maxwell_2d_minmod_x_right_reconstruction(&pec_point, &pec_point, &pec_point,
                                                           &a, &b, &c, &pec_parameters, &hi);
    } else {
        hyperbolic_maxwell_2d_minmod_y_left_reconstruction(&pec_point, &pec_point, &pec_point,
                                                          &a, &b, &c, &pec_parameters, &lo);
        hyperbolic_maxwell_2d_minmod_y_right_reconstruction(&pec_point, &pec_point, &pec_point,
                                                           &a, &b, &c, &pec_parameters, &hi);
    }
    *left = pec_physical(axis, pec_upstream_trace(lo));
    *right = pec_physical(axis, pec_upstream_trace(hi));
}

static inline ck_pec_state pec_upstream_flux(enum pec_axis axis, ck_pec_state q)
{
    const hyperbolic_maxwell_2d_state u = pec_upstream_state(q);
    hyperbolic_maxwell_2d_flux f;
    if (axis == PEC_X) {
        hyperbolic_maxwell_2d_x_flux(&pec_point, &pec_parameters, &u, &f);
    } else {
        hyperbolic_maxwell_2d_y_flux(&pec_point, &pec_parameters, &u, &f);
    }
    return (ck_pec_state){{f.flux_Ex, f.flux_Ey, f.flux_Ez, f.flux_Bx, f.flux_By, f.flux_Bz,
                           f.flux_phi, f.flux_psi}};
}

static inline ck_pec_state pec_upstream_delta(hyperbolic_maxwell_2d_lax_friedrichs_fluctuation f)
{
    return (ck_pec_state){{f.fluctuation_Ex, f.fluctuation_Ey, f.fluctuation_Ez, f.fluctuation_Bx,
                           f.fluctuation_By, f.fluctuation_Bz, f.fluctuation_phi, f.fluctuation_psi}};
}

static inline void pec_upstream_waves(enum pec_axis axis, ck_pec_state left, ck_pec_state right,
                                      ck_pec_state *minus, ck_pec_state *plus)
{
    const hyperbolic_maxwell_2d_state a = pec_upstream_state(left);
    const hyperbolic_maxwell_2d_state b = pec_upstream_state(right);
    hyperbolic_maxwell_2d_lax_friedrichs_fluctuation ml, mr;
    if (axis == PEC_X) {
        hyperbolic_maxwell_2d_lax_friedrichs_x_left_fluctuation(&pec_point, &pec_point, &a, &b,
                                                              &pec_parameters, &ml);
        hyperbolic_maxwell_2d_lax_friedrichs_x_right_fluctuation(&pec_point, &pec_point, &a, &b,
                                                               &pec_parameters, &mr);
    } else {
        hyperbolic_maxwell_2d_lax_friedrichs_y_left_fluctuation(&pec_point, &pec_point, &a, &b,
                                                              &pec_parameters, &ml);
        hyperbolic_maxwell_2d_lax_friedrichs_y_right_fluctuation(&pec_point, &pec_point, &a, &b,
                                                               &pec_parameters, &mr);
    }
    *minus = pec_upstream_delta(ml);
    *plus = pec_upstream_delta(mr);
}

static inline ck_pec_state pec_upstream_volume(enum pec_axis axis, ck_pec_state left,
                                               ck_pec_state right)
{
    const ck_pec_state fl = pec_upstream_flux(axis, left);
    ck_pec_state fr = pec_upstream_flux(axis, right);
    for (size_t m = 0; m < CK_PEC_COMPONENTS; ++m) {
        fr.v[m] -= fl.v[m];
    }
    return fr;
}

#define PEC_EULER pec_upstream_euler
#define PEC_RECONSTRUCT pec_upstream_reconstruct
#define PEC_WAVES pec_upstream_waves
#define PEC_VOLUME pec_upstream_volume
#include "../../../solver/pec_spatial.h"

ck_pec_status pec_upstream_plan_create(size_t n, double final_time, double cfl, ck_pec_plan **out)
{
    return pec_create_with_euler(n, final_time, cfl, pec_upstream_euler, out);
}
