#include "adapter.h"
#include "advection_cube_internal.h"

#include <math.h>

#ifndef CK_ADVECTION_CUBE_PIN
#error Define CK_ADVECTION_CUBE_PIN to the pinned linear_advection_3d.c path
#endif

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wgnu-empty-struct"
#pragma clang diagnostic ignored "-Wstrict-prototypes"
#pragma clang diagnostic ignored "-Wunused-function"
#pragma clang diagnostic ignored "-Wunused-parameter"
#pragma clang diagnostic ignored "-Wunused-variable"
#define main ck_advection_cube_pin_main
#include CK_ADVECTION_CUBE_PIN
#undef main
#pragma clang diagnostic pop

/* The selected functions are translation-invariant. */
static const linear_advection_3d_coordinates origin = {0, 0, 0};

static inline linear_advection_3d_parameters parameters(const double velocity[3])
{
    return (linear_advection_3d_parameters){.ax = velocity[0], .ay = velocity[1], .az = velocity[2]};
}

#define AC_PINNED_AXIS(axis, index)                                                                  \
    static inline double ck_ac_public_##axis##_flux(const double velocity[3], double state)          \
    {                                                                                                \
        const linear_advection_3d_parameters para = parameters(velocity);                            \
        const linear_advection_3d_state u = {state};                                                 \
        linear_advection_3d_flux result;                                                             \
        linear_advection_3d_##axis##_flux(&origin, &para, &u, &result);                                \
        return result.flux_f;                                                                        \
    }                                                                                                \
    static inline void ck_ac_public_##axis##_reconstruct(                                            \
        const double velocity[3], double previous, double center, double next, double *left, double *right) \
    {                                                                                                \
        const linear_advection_3d_parameters para = parameters(velocity);                            \
        const linear_advection_3d_state p = {previous}, q = {center}, n = {next};                     \
        linear_advection_3d_minmod_reconstruction lo, hi;                                            \
        linear_advection_3d_minmod_##axis##_left_reconstruction(                                     \
            &origin, &origin, &origin, &p, &q, &n, &para, &lo);                                      \
        linear_advection_3d_minmod_##axis##_right_reconstruction(                                    \
            &origin, &origin, &origin, &p, &q, &n, &para, &hi);                                      \
        *left = lo.reconstruction_f;                                                                \
        *right = hi.reconstruction_f;                                                               \
    }                                                                                                \
    static inline void ck_ac_public_##axis##_raw(                                                    \
        const double velocity[3], double left, double right, double *minus, double *plus)              \
    {                                                                                                \
        const linear_advection_3d_parameters para = parameters(velocity);                            \
        const linear_advection_3d_state l = {left}, r = {right};                                     \
        linear_advection_3d_lax_friedrichs_fluctuation m, p;                                          \
        linear_advection_3d_lax_friedrichs_##axis##_left_fluctuation(&origin, &origin, &l, &r, &para, &m); \
        linear_advection_3d_lax_friedrichs_##axis##_right_fluctuation(&origin, &origin, &l, &r, &para, &p); \
        *minus = m.fluctuation_f;                                                                    \
        *plus = p.fluctuation_f;                                                                     \
    }                                                                                                \
    static inline void ck_ac_public_##axis##_guarded(                                                \
        const double velocity[3], double left, double right, double *minus, double *plus)              \
    {                                                                                                \
        if (velocity[index] == 0.0) {                                                                \
            *minus = 0.0;                                                                            \
            *plus = 0.0;                                                                             \
        } else {                                                                                     \
            ck_ac_public_##axis##_raw(velocity, left, right, minus, plus);                           \
        }                                                                                            \
    }

AC_PINNED_AXIS(x, 0)
AC_PINNED_AXIS(y, 1)
AC_PINNED_AXIS(z, 2)
#undef AC_PINNED_AXIS

#define AC_STAGE ck_advection_cube_public_guarded_stage
#define AC_X_SWEEP ck_advection_cube_public_guarded_x_sweep
#define AC_Y_SWEEP ck_advection_cube_public_guarded_y_sweep
#define AC_Z_SWEEP ck_advection_cube_public_guarded_z_sweep
#define AC_X_RECONSTRUCT ck_ac_public_x_reconstruct
#define AC_Y_RECONSTRUCT ck_ac_public_y_reconstruct
#define AC_Z_RECONSTRUCT ck_ac_public_z_reconstruct
#define AC_X_WAVES ck_ac_public_x_guarded
#define AC_Y_WAVES ck_ac_public_y_guarded
#define AC_Z_WAVES ck_ac_public_z_guarded
#define AC_X_FLUX ck_ac_public_x_flux
#define AC_Y_FLUX ck_ac_public_y_flux
#define AC_Z_FLUX ck_ac_public_z_flux
#include "advection_cube_spatial.inc"

#define AC_STAGE ck_advection_cube_public_raw_stage
#define AC_X_SWEEP ck_advection_cube_public_raw_x_sweep
#define AC_Y_SWEEP ck_advection_cube_public_raw_y_sweep
#define AC_Z_SWEEP ck_advection_cube_public_raw_z_sweep
#define AC_X_RECONSTRUCT ck_ac_public_x_reconstruct
#define AC_Y_RECONSTRUCT ck_ac_public_y_reconstruct
#define AC_Z_RECONSTRUCT ck_ac_public_z_reconstruct
#define AC_X_WAVES ck_ac_public_x_raw
#define AC_Y_WAVES ck_ac_public_y_raw
#define AC_Z_WAVES ck_ac_public_z_raw
#define AC_X_FLUX ck_ac_public_x_flux
#define AC_Y_FLUX ck_ac_public_y_flux
#define AC_Z_FLUX ck_ac_public_z_flux
#include "advection_cube_spatial.inc"

ck_advection_cube_status ck_advection_cube_public_guarded_solve(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_observer observer, void *context)
{
    return ck_advection_cube_run(config, initial, out, stats, observer, NULL, context,
                              ck_advection_cube_public_guarded_stage);
}

ck_advection_cube_status ck_advection_cube_public_raw_solve(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_observer observer, void *context)
{
    return ck_advection_cube_run(config, initial, out, stats, observer, NULL, context,
                              ck_advection_cube_public_raw_stage);
}

ck_advection_cube_status ck_advection_cube_public_guarded_solve_observed(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_stage_observer observer, void *context)
{
    return ck_advection_cube_run(config, initial, out, stats, NULL, observer, context,
                              ck_advection_cube_public_guarded_stage);
}

ck_advection_cube_status ck_advection_cube_public_raw_solve_observed(
    const ck_advection_cube_config *config, const double *initial, double *out,
    ck_advection_cube_stats *stats, ck_advection_cube_stage_observer observer, void *context)
{
    return ck_advection_cube_run(config, initial, out, stats, NULL, observer, context,
                              ck_advection_cube_public_raw_stage);
}

void ck_advection_cube_public_fluctuations(
    int axis, int guard, const double velocity[3], double left, double right, double *minus, double *plus)
{
    if (minus == NULL || plus == NULL) {
        return;
    }
    if (velocity == NULL || axis < 0 || axis > 2) {
        *minus = NAN;
        *plus = NAN;
    } else if (axis == 0) {
        if (guard) {
            ck_ac_public_x_guarded(velocity, left, right, minus, plus);
        } else {
            ck_ac_public_x_raw(velocity, left, right, minus, plus);
        }
    } else if (axis == 1) {
        if (guard) {
            ck_ac_public_y_guarded(velocity, left, right, minus, plus);
        } else {
            ck_ac_public_y_raw(velocity, left, right, minus, plus);
        }
    } else {
        if (guard) {
            ck_ac_public_z_guarded(velocity, left, right, minus, plus);
        } else {
            ck_ac_public_z_raw(velocity, left, right, minus, plus);
        }
    }
}
