#define main lanyon_rotation_unused_main
#include <linear_advection_2d.c>
#undef main

#include "fv2_internal.h"

#define LA(name) linear_advection_2d_##name

typedef LA(coordinates) Point;
typedef LA(parameters) Parameters;
typedef LA(state) State;

static inline double face(const ck_fv2_plan *p, int y, double a, double far_left, double left,
                          double right, double far_right)
{
    if (a == 0.0) {
        return 0.0;
    }
    const double h = p->info.dx;
    const Point l2 = {y ? 0 : -h, y ? -h : 0}, l = {0.0, 0.0};
    const Point r = {y ? 0 : h, y ? h : 0}, r2 = {2*r.x, 2*r.y};
    const State far_west = {far_left}, west = {left}, east = {right}, far_east = {far_right};
    const Parameters params = {y ? 0 : a, y ? a : 0};
    LA(minmod_reconstruction) u_left, u_right;
    LA(flux) physical_flux;
    LA(lax_friedrichs_fluctuation) minus;
    if (y) {
        LA(minmod_y_right_reconstruction)(&l2, &l, &r, &far_west, &west, &east, &params, &u_left);
        LA(minmod_y_left_reconstruction)(&l, &r, &r2, &west, &east, &far_east, &params, &u_right);
        const State u_l = {u_left.reconstruction_f}, u_r = {u_right.reconstruction_f};
        LA(y_flux)(&l, &params, &u_l, &physical_flux);
        LA(lax_friedrichs_y_left_fluctuation)(&l, &r, &u_l, &u_r, &params, &minus);
    } else {
        LA(minmod_x_right_reconstruction)(&l2, &l, &r, &far_west, &west, &east, &params, &u_left);
        LA(minmod_x_left_reconstruction)(&l, &r, &r2, &west, &east, &far_east, &params, &u_right);
        const State u_l = {u_left.reconstruction_f}, u_r = {u_right.reconstruction_f};
        LA(x_flux)(&l, &params, &u_l, &physical_flux);
        LA(lax_friedrichs_x_left_fluctuation)(&l, &r, &u_l, &u_r, &params, &minus);
    }
    return physical_flux.flux_f + minus.fluctuation_f;
}

static inline double fv2_x_face(const ck_fv2_plan *p, double a, double far_left, double left,
                               double right, double far_right)
{
    return face(p, 0, a, far_left, left, right, far_right);
}

static inline double fv2_y_face(const ck_fv2_plan *p, double a, double far_left, double left,
                               double right, double far_right)
{
    return face(p, 1, a, far_left, left, right, far_right);
}

#define FV2_ROTATION fv2_lanyon_rotation
#include "fv2_rotation.h"
