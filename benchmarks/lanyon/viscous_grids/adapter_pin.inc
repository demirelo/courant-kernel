/* One translation unit and one pinned file per dimension. */
#include "adapter.h"
#include "viscous_grids_internal.h"

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wstrict-prototypes"
#pragma clang diagnostic ignored "-Wunused-function"
#pragma clang diagnostic ignored "-Wunused-parameter"
#pragma clang diagnostic ignored "-Wunused-variable"
#define main VG_PIN_MAIN
#include VG_PIN_PATH
#undef main
#pragma clang diagnostic pop

#define VG_JOIN_IMPL(a, b) a##b
#define VG_JOIN(a, b) VG_JOIN_IMPL(a, b)
#define PIN(name) VG_JOIN(VG_PIN_PREFIX, name)
#define API(name) VG_JOIN(VG_API_PREFIX, name)

static const PIN(_coordinates) origin = {0};

int API(_valid_viscosity)(double viscosity)
{
    const PIN(_parameters) parameters = {viscosity};
    return PIN(_parameters_valid)(&parameters);
}

#define VG_COMPONENTS(axis)                                                                        \
    static inline double public_##axis##_flux(double viscosity, double state)                       \
    {                                                                                              \
        const PIN(_parameters) parameters = {viscosity};                                           \
        const PIN(_state) u = {state};                                                              \
        PIN(_flux) output;                                                                         \
        PIN(_##axis##_flux)(&origin, &parameters, &u, &output);                                      \
        return output.flux_f;                                                                      \
    }                                                                                              \
    static inline void public_##axis##_reconstruct(                                                 \
        double viscosity, double previous, double center, double next, double *left, double *right) \
    {                                                                                              \
        const PIN(_parameters) parameters = {viscosity};                                           \
        const PIN(_state) p = {previous}, q = {center}, n = {next};                                  \
        PIN(_minmod_reconstruction) lo, hi;                                                        \
        PIN(_minmod_##axis##_left_reconstruction)(                                                  \
            &origin, &origin, &origin, &p, &q, &n, &parameters, &lo);                                \
        PIN(_minmod_##axis##_right_reconstruction)(                                                 \
            &origin, &origin, &origin, &p, &q, &n, &parameters, &hi);                                \
        *left = lo.reconstruction_f;                                                               \
        *right = hi.reconstruction_f;                                                              \
    }                                                                                              \
    static inline void public_##axis##_raw(                                                         \
        double viscosity, double left, double right, double *minus, double *plus)                  \
    {                                                                                              \
        const PIN(_parameters) parameters = {viscosity};                                           \
        const PIN(_state) l = {left}, r = {right};                                                   \
        PIN(_lax_friedrichs_fluctuation) m, p;                                                       \
        PIN(_lax_friedrichs_##axis##_left_fluctuation)(&origin, &origin, &l, &r, &parameters, &m);     \
        PIN(_lax_friedrichs_##axis##_right_fluctuation)(&origin, &origin, &l, &r, &parameters, &p);    \
        *minus = m.fluctuation_f;                                                                  \
        *plus = p.fluctuation_f;                                                                   \
    }                                                                                              \
    static inline void public_##axis##_guarded(                                                     \
        double viscosity, double left, double right, double *minus, double *plus)                  \
    {                                                                                              \
        if (left == 0.0 && right == 0.0) {                                                           \
            *minus = 0.0;                                                                          \
            *plus = 0.0;                                                                           \
        } else {                                                                                   \
            public_##axis##_raw(viscosity, left, right, minus, plus);                               \
        }                                                                                          \
    }

VG_COMPONENTS(x)
VG_COMPONENTS(y)
#if ADAPTER_D == 3
VG_COMPONENTS(z)
#endif
#undef VG_COMPONENTS

#include "adapter_gradient.inc"

#define VG_D ADAPTER_D
#define VG_STAGE API(_raw_stage)
#define VG_X_SWEEP API(_raw_x_sweep)
#define VG_X_RECONSTRUCT public_x_reconstruct
#define VG_X_WAVES public_x_raw
#define VG_X_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, j) \
    public_x_diffusion(n, dx, viscosity, input, i, j, NULL)
#define VG_X_FLUX public_x_flux
#define VG_Y_SWEEP API(_raw_y_sweep)
#define VG_Y_RECONSTRUCT public_y_reconstruct
#define VG_Y_WAVES public_y_raw
#define VG_Y_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, j) \
    public_y_diffusion(n, dx, viscosity, input, i, j, NULL)
#define VG_Y_FLUX public_y_flux
#define VG_Z_SWEEP API(_raw_z_sweep)
#define VG_Z_RECONSTRUCT public_z_reconstruct
#define VG_Z_WAVES public_z_raw
#define VG_Z_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, j) \
    public_z_diffusion(n, dx, viscosity, input, i, j, NULL)
#define VG_Z_FLUX public_z_flux
#include "viscous_grids_spatial.inc"

#define VG_D ADAPTER_D
#define VG_STAGE API(_guarded_stage)
#define VG_X_SWEEP API(_guarded_x_sweep)
#define VG_X_RECONSTRUCT public_x_reconstruct
#define VG_X_WAVES public_x_guarded
#define VG_X_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, j) \
    public_x_diffusion(n, dx, viscosity, input, i, j, NULL)
#define VG_X_FLUX public_x_flux
#define VG_Y_SWEEP API(_guarded_y_sweep)
#define VG_Y_RECONSTRUCT public_y_reconstruct
#define VG_Y_WAVES public_y_guarded
#define VG_Y_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, j) \
    public_y_diffusion(n, dx, viscosity, input, i, j, NULL)
#define VG_Y_FLUX public_y_flux
#define VG_Z_SWEEP API(_guarded_z_sweep)
#define VG_Z_RECONSTRUCT public_z_reconstruct
#define VG_Z_WAVES public_z_guarded
#define VG_Z_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, j) \
    public_z_diffusion(n, dx, viscosity, input, i, j, NULL)
#define VG_Z_FLUX public_z_flux
#include "viscous_grids_spatial.inc"

#define VG_PROBE_AXIS(axis)                                                                       \
    static inline void probe_##axis(                                                               \
        size_t n, double viscosity, const double *field, size_t previous, size_t i, size_t j,       \
        size_t next, int guarded, ck_viscous_grids_probe_result *out)                                \
    {                                                                                              \
        double l, r;                                                                               \
        public_##axis##_reconstruct(viscosity, field[previous], field[i], field[j],                 \
                                   &out->trace_left, &out->trace_right);                           \
        public_##axis##_reconstruct(viscosity, field[i], field[j], field[next], &l, &r);             \
        out->flux = public_##axis##_flux(viscosity, field[i]);                                       \
        if (guarded) {                                                                             \
            public_##axis##_guarded(viscosity, out->trace_right, l, &out->minus, &out->plus);       \
        } else {                                                                                   \
            public_##axis##_raw(viscosity, out->trace_right, l, &out->minus, &out->plus);            \
        }                                                                                          \
        const double dx = 1.0 / (double)n;                                                          \
        out->viscous_flux = public_##axis##_diffusion(n, dx, viscosity, field, i, j, out);           \
    }

VG_PROBE_AXIS(x)
VG_PROBE_AXIS(y)
#if ADAPTER_D == 3
VG_PROBE_AXIS(z)
#endif
#undef VG_PROBE_AXIS

void API(_probe)(size_t n, double viscosity, size_t axis, const double *field, size_t i,
                 int guarded, ck_viscous_grids_probe_result *out)
{
    const size_t stride = ck_vg_stride(n, axis);
    const size_t previous = ck_vg_neighbor(i, n, stride, 0);
    const size_t j = ck_vg_neighbor(i, n, stride, 1);
    const size_t next = ck_vg_neighbor(j, n, stride, 1);
    out->parameter_valid = API(_valid_viscosity)(viscosity);
    if (axis == 0) {
        probe_x(n, viscosity, field, previous, i, j, next, guarded, out);
#if ADAPTER_D == 3
    } else if (axis == 2) {
        probe_z(n, viscosity, field, previous, i, j, next, guarded, out);
#endif
    } else {
        probe_y(n, viscosity, field, previous, i, j, next, guarded, out);
    }
}

#undef API
#undef PIN
#undef VG_JOIN
#undef VG_JOIN_IMPL
