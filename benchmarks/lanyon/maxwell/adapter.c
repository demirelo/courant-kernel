#include "../../../solver/mx2_internal.h"

#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-variable"
#pragma clang diagnostic ignored "-Wunused-parameter"
#pragma clang diagnostic ignored "-Wunused-function"
#pragma clang diagnostic ignored "-Wstrict-prototypes"
#pragma clang diagnostic ignored "-Wreturn-type"
#endif
#define main mx2_lanyon_unused_main
#include <maxwell_2d.c>
#undef main
#if defined(__clang__)
#pragma clang diagnostic pop
#endif

static inline maxwell_2d_state mx2_upstream_state(ck_mx2_state q)
{
    return (maxwell_2d_state){q.v[0], q.v[1], q.v[2], q.v[3], q.v[4], q.v[5]};
}

static inline void mx2_upstream_raw_reconstruct(enum mx2_axis axis, ck_mx2_state before,
                                                ck_mx2_state center, ck_mx2_state after,
                                                ck_mx2_state *left, ck_mx2_state *right)
{
    const maxwell_2d_coordinates point = {0.0, 0.0};
    const maxwell_2d_parameters parameters = {1.0};
    const maxwell_2d_state qm = mx2_upstream_state(before);
    const maxwell_2d_state q = mx2_upstream_state(center);
    const maxwell_2d_state qp = mx2_upstream_state(after);
    maxwell_2d_minmod_reconstruction lo, hi;
    if (axis == MX2_X) {
        maxwell_2d_minmod_x_left_reconstruction(&point, &point, &point, &qm, &q, &qp,
                                                &parameters, &lo);
        maxwell_2d_minmod_x_right_reconstruction(&point, &point, &point, &qm, &q, &qp,
                                                 &parameters, &hi);
    } else {
        maxwell_2d_minmod_y_left_reconstruction(&point, &point, &point, &qm, &q, &qp,
                                                &parameters, &lo);
        maxwell_2d_minmod_y_right_reconstruction(&point, &point, &point, &qm, &q, &qp,
                                                 &parameters, &hi);
    }
    *left = (ck_mx2_state){{lo.reconstruction_Ex, lo.reconstruction_Ey, lo.reconstruction_Ez,
                            lo.reconstruction_Bx, lo.reconstruction_By, lo.reconstruction_Bz}};
    *right = (ck_mx2_state){{hi.reconstruction_Ex, hi.reconstruction_Ey, hi.reconstruction_Ez,
                             hi.reconstruction_Bx, hi.reconstruction_By, hi.reconstruction_Bz}};
}

static inline void mx2_upstream_projected_reconstruct(enum mx2_axis axis, ck_mx2_state before,
                                                      ck_mx2_state center, ck_mx2_state after,
                                                      ck_mx2_state *left, ck_mx2_state *right)
{
    ck_mx2_state lo, hi;
    mx2_upstream_raw_reconstruct(axis, mx2_characteristics(axis, before),
                                 mx2_characteristics(axis, center),
                                 mx2_characteristics(axis, after), &lo, &hi);
    /* Physical traces have zero longitudinal jumps. Thus the public LF
     * components agree with the signed Maxwell projectors at c=1. */
    *left = mx2_transverse(axis, lo);
    *right = mx2_transverse(axis, hi);
}

static inline void mx2_upstream_waves(enum mx2_axis axis, ck_mx2_state left, ck_mx2_state right,
                                     ck_mx2_state *minus, ck_mx2_state *plus)
{
    const maxwell_2d_coordinates point = {0.0, 0.0};
    const maxwell_2d_parameters parameters = {1.0};
    const maxwell_2d_state ql = mx2_upstream_state(left);
    const maxwell_2d_state qr = mx2_upstream_state(right);
    maxwell_2d_lax_friedrichs_fluctuation ml, mr;
    if (axis == MX2_X) {
        maxwell_2d_lax_friedrichs_x_left_fluctuation(&point, &point, &ql, &qr, &parameters, &ml);
        maxwell_2d_lax_friedrichs_x_right_fluctuation(&point, &point, &ql, &qr, &parameters, &mr);
    } else {
        maxwell_2d_lax_friedrichs_y_left_fluctuation(&point, &point, &ql, &qr, &parameters, &ml);
        maxwell_2d_lax_friedrichs_y_right_fluctuation(&point, &point, &ql, &qr, &parameters, &mr);
    }
    *minus = (ck_mx2_state){{ml.fluctuation_Ex, ml.fluctuation_Ey, ml.fluctuation_Ez,
                             ml.fluctuation_Bx, ml.fluctuation_By, ml.fluctuation_Bz}};
    *plus = (ck_mx2_state){{mr.fluctuation_Ex, mr.fluctuation_Ey, mr.fluctuation_Ez,
                            mr.fluctuation_Bx, mr.fluctuation_By, mr.fluctuation_Bz}};
}

static inline ck_mx2_state mx2_upstream_volume(enum mx2_axis axis, ck_mx2_state left,
                                              ck_mx2_state right)
{
    const maxwell_2d_coordinates point = {0.0, 0.0};
    const maxwell_2d_parameters parameters = {1.0};
    const maxwell_2d_state ql = mx2_upstream_state(left);
    const maxwell_2d_state qr = mx2_upstream_state(right);
    maxwell_2d_flux fl, fr;
    if (axis == MX2_X) {
        maxwell_2d_x_flux(&point, &parameters, &ql, &fl);
        maxwell_2d_x_flux(&point, &parameters, &qr, &fr);
    } else {
        maxwell_2d_y_flux(&point, &parameters, &ql, &fl);
        maxwell_2d_y_flux(&point, &parameters, &qr, &fr);
    }
    return (ck_mx2_state){{fr.flux_Ex - fl.flux_Ex, fr.flux_Ey - fl.flux_Ey, fr.flux_Ez - fl.flux_Ez,
                           fr.flux_Bx - fl.flux_Bx, fr.flux_By - fl.flux_By, fr.flux_Bz - fl.flux_Bz}};
}

#define MX2_EULER mx2_lanyon_projected_euler
#define MX2_RECONSTRUCT mx2_upstream_projected_reconstruct
#define MX2_WAVES mx2_upstream_waves
#define MX2_VOLUME mx2_upstream_volume
#include "../../../solver/mx2_spatial.h"

#define MX2_EULER mx2_lanyon_raw_euler
#define MX2_RECONSTRUCT mx2_upstream_raw_reconstruct
#define MX2_WAVES mx2_upstream_waves
#define MX2_VOLUME mx2_upstream_volume
#include "../../../solver/mx2_spatial.h"

ck_mx2_status mx2_lanyon_plan_create(size_t n, double final_time, double cfl, ck_mx2_plan **out)
{
    return mx2_create_with_euler(n, final_time, cfl, mx2_lanyon_projected_euler, out);
}

ck_mx2_status mx2_lanyon_raw_plan_create(size_t n, double final_time, double cfl, ck_mx2_plan **out)
{
    return mx2_create_with_euler(n, final_time, cfl, mx2_lanyon_raw_euler, out);
}
