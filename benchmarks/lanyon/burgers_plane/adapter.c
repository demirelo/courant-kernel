#include "adapter.h"
#include "burgers_plane_internal.h"

#include <math.h>

#ifndef CK_BURGERS_PLANE_PIN
#error Define CK_BURGERS_PLANE_PIN to the pinned inviscid_burgers_2d.c path
#endif

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wgnu-empty-struct"
#pragma clang diagnostic ignored "-Wstrict-prototypes"
#pragma clang diagnostic ignored "-Wunused-function"
#pragma clang diagnostic ignored "-Wunused-parameter"
#pragma clang diagnostic ignored "-Wunused-variable"
#define main ck_burgers_plane_pin_main
#include CK_BURGERS_PLANE_PIN
#undef main
#pragma clang diagnostic pop

/* None of the selected pinned scalar functions uses its coordinates or
 * parameters in the result. Both axes still call their own functions. */
static const inviscid_burgers_2d_coordinates origin = {0, 0};

#define BP_PINNED_AXIS(axis)                                                                        \
    static inline double ck_bp_public_##axis##_flux(double state)                                    \
    {                                                                                              \
        const inviscid_burgers_2d_state u = {state};                                                  \
        inviscid_burgers_2d_flux result;                                                             \
        inviscid_burgers_2d_##axis##_flux(&origin, NULL, &u, &result);                                 \
        return result.flux_f;                                                                       \
    }                                                                                              \
    static inline void ck_bp_public_##axis##_reconstruct(double previous, double center, double next,\
                                                          double *left, double *right)              \
    {                                                                                              \
        const inviscid_burgers_2d_state p = {previous}, q = {center}, n = {next};                      \
        inviscid_burgers_2d_minmod_reconstruction lo, hi;                                            \
        inviscid_burgers_2d_minmod_##axis##_left_reconstruction(                                     \
            &origin, &origin, &origin, &p, &q, &n, NULL, &lo);                                         \
        inviscid_burgers_2d_minmod_##axis##_right_reconstruction(                                    \
            &origin, &origin, &origin, &p, &q, &n, NULL, &hi);                                         \
        *left = lo.reconstruction_f;                                                                \
        *right = hi.reconstruction_f;                                                               \
    }                                                                                              \
    static inline void ck_bp_public_##axis##_raw(double left, double right, double *minus, double *plus)\
    {                                                                                              \
        const inviscid_burgers_2d_state l = {left}, r = {right};                                      \
        inviscid_burgers_2d_lax_friedrichs_fluctuation m, p;                                          \
        inviscid_burgers_2d_lax_friedrichs_##axis##_left_fluctuation(&origin, &origin, &l, &r, NULL, &m);\
        inviscid_burgers_2d_lax_friedrichs_##axis##_right_fluctuation(&origin, &origin, &l, &r, NULL, &p);\
        *minus = m.fluctuation_f;                                                                    \
        *plus = p.fluctuation_f;                                                                     \
    }                                                                                              \
    static inline void ck_bp_public_##axis##_guarded(double left, double right, double *minus, double *plus)\
    {                                                                                              \
        if (left == 0 && right == 0) {                                                               \
            *minus = 0;                                                                             \
            *plus = 0;                                                                              \
        } else {                                                                                   \
            ck_bp_public_##axis##_raw(left, right, minus, plus);                                      \
        }                                                                                          \
    }

BP_PINNED_AXIS(x)
BP_PINNED_AXIS(y)
#undef BP_PINNED_AXIS

#define BP_STAGE ck_burgers_plane_public_guarded_stage
#define BP_X_RECONSTRUCT ck_bp_public_x_reconstruct
#define BP_Y_RECONSTRUCT ck_bp_public_y_reconstruct
#define BP_X_WAVES ck_bp_public_x_guarded
#define BP_Y_WAVES ck_bp_public_y_guarded
#define BP_X_FLUX ck_bp_public_x_flux
#define BP_Y_FLUX ck_bp_public_y_flux
#include "burgers_plane_spatial.inc"

#define BP_STAGE ck_burgers_plane_public_raw_stage
#define BP_X_RECONSTRUCT ck_bp_public_x_reconstruct
#define BP_Y_RECONSTRUCT ck_bp_public_y_reconstruct
#define BP_X_WAVES ck_bp_public_x_raw
#define BP_Y_WAVES ck_bp_public_y_raw
#define BP_X_FLUX ck_bp_public_x_flux
#define BP_Y_FLUX ck_bp_public_y_flux
#include "burgers_plane_spatial.inc"

ck_burgers_plane_status ck_burgers_plane_public_guarded_solve(
    const ck_burgers_plane_config *config, const double *initial, double *out,
    ck_burgers_plane_stats *stats, ck_burgers_plane_observer observer, void *context)
{
    return ck_burgers_plane_run(config, initial, out, stats, observer, context,
                              ck_burgers_plane_public_guarded_stage);
}

ck_burgers_plane_status ck_burgers_plane_public_raw_solve(
    const ck_burgers_plane_config *config, const double *initial, double *out,
    ck_burgers_plane_stats *stats, ck_burgers_plane_observer observer, void *context)
{
    return ck_burgers_plane_run(config, initial, out, stats, observer, context,
                              ck_burgers_plane_public_raw_stage);
}

void ck_burgers_plane_public_fluctuations(
    int axis, int guard, double left, double right, double *minus, double *plus)
{
    if (minus == NULL || plus == NULL) {
        return;
    }
    if (axis == 0) {
        if (guard) {
            ck_bp_public_x_guarded(left, right, minus, plus);
        } else {
            ck_bp_public_x_raw(left, right, minus, plus);
        }
    } else if (axis == 1) {
        if (guard) {
            ck_bp_public_y_guarded(left, right, minus, plus);
        } else {
            ck_bp_public_y_raw(left, right, minus, plus);
        }
    } else {
        *minus = NAN;
        *plus = NAN;
    }
}
