/* One instantiation per pinned translation unit. */
#include "adapter.h"
#include "viscous_line_internal.h"

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wstrict-prototypes"
#pragma clang diagnostic ignored "-Wunused-function"
#pragma clang diagnostic ignored "-Wunused-parameter"
#pragma clang diagnostic ignored "-Wunused-variable"
#define main VL_PIN_MAIN
#include VL_PIN_PATH
#undef main
#pragma clang diagnostic pop

#define VL_JOIN_IMPL(a, b) a##b
#define VL_JOIN(a, b) VL_JOIN_IMPL(a, b)
#define PIN(name) VL_JOIN(VL_PIN_PREFIX, name)
#define API(name) VL_JOIN(VL_API_PREFIX, name)

static const PIN(_coordinates) origin = {0};

static int valid_viscosity(double viscosity)
{
    const PIN(_parameters) parameters = {viscosity};
    return PIN(_parameters_valid)(&parameters);
}

static inline double public_flux(double viscosity, double state)
{
    const PIN(_parameters) parameters = {viscosity};
    const PIN(_state) u = {state};
    PIN(_flux) output;
    PIN(_x_flux)(&origin, &parameters, &u, &output);
    return output.flux_f;
}

static inline void public_reconstruct(double viscosity, double previous, double center, double next,
                                      double *left, double *right)
{
    const PIN(_parameters) parameters = {viscosity};
    const PIN(_state) p = {previous}, q = {center}, n = {next};
    PIN(_minmod_reconstruction) lo, hi;
    PIN(_minmod_x_left_reconstruction)(
        &origin, &origin, &origin, &p, &q, &n, &parameters, &lo);
    PIN(_minmod_x_right_reconstruction)(
        &origin, &origin, &origin, &p, &q, &n, &parameters, &hi);
    *left = lo.reconstruction_f;
    *right = hi.reconstruction_f;
}

static inline void raw_waves(double viscosity, double left, double right, double *minus, double *plus)
{
    const PIN(_parameters) parameters = {viscosity};
    const PIN(_state) l = {left}, r = {right};
    PIN(_lax_friedrichs_fluctuation) m, p;
    PIN(_lax_friedrichs_x_left_fluctuation)(&origin, &origin, &l, &r, &parameters, &m);
    PIN(_lax_friedrichs_x_right_fluctuation)(&origin, &origin, &l, &r, &parameters, &p);
    *minus = m.fluctuation_f;
    *plus = p.fluctuation_f;
}

static inline void guarded_waves(double viscosity, double left, double right, double *minus, double *plus)
{
    if (left == 0.0 && right == 0.0) {
        *minus = 0.0;
        *plus = 0.0;
    } else {
        raw_waves(viscosity, left, right, minus, plus);
    }
}

static inline double public_diffusion(double viscosity, double x_left, double x_right,
                                     double left, double right, double *state, double *gradient)
{
    const PIN(_parameters) parameters = {viscosity};
    const PIN(_coordinates) xl = {x_left}, xr = {x_right}, xf = {0.5 * (x_left + x_right)};
    const PIN(_state) l = {left}, r = {right};
    PIN(_centered_diffusion_interface_state) face_state;
    PIN(_centered_diffusion_interface_gradient) face_gradient;
    PIN(_centered_diffusion_x_interface_state)(&xl, &xr, &l, &r, &parameters, &face_state);
    PIN(_centered_diffusion_x_interface_gradient)(&xl, &xr, &l, &r, &parameters, &face_gradient);
    const PIN(_state) u = {face_state.interface_f};
    PIN(_gradient) du = {face_gradient.interface_f_x};
    PIN(_diffusive_flux) result;
    PIN(_x_diffusive_flux)(&xf, &parameters, &u, &du, &result);
    if (state != NULL) {
        *state = face_state.interface_f;
        *gradient = face_gradient.interface_f_x;
    }
    return result.diffusive_flux_f;
}

#define VL_STAGE API(_raw_stage)
#define VL_RECONSTRUCT public_reconstruct
#define VL_WAVES raw_waves
#define VL_DIFFUSION(viscosity, dx, inverse_dx, left, right) \
    public_diffusion(viscosity, 0.0, dx, left, right, NULL, NULL)
#define VL_FLUX public_flux
#include "viscous_line_spatial.inc"

#define VL_STAGE API(_guarded_stage)
#define VL_RECONSTRUCT public_reconstruct
#define VL_WAVES guarded_waves
#define VL_DIFFUSION(viscosity, dx, inverse_dx, left, right) \
    public_diffusion(viscosity, 0.0, dx, left, right, NULL, NULL)
#define VL_FLUX public_flux
#include "viscous_line_spatial.inc"

#define VL_ADAPTER(mode)                                                                  \
    ck_viscous_line_status API(_##mode##_solve)(                                           \
        const ck_viscous_line_config *config, const double *initial, double *out,          \
        ck_viscous_line_stats *stats, ck_viscous_line_observer observer, void *context)     \
    {                                                                                     \
        return ck_viscous_line_run(config, initial, out, stats, observer, NULL, context,   \
                                   API(_##mode##_stage), valid_viscosity);                 \
    }                                                                                     \
    ck_viscous_line_status API(_##mode##_solve_observed)(                                  \
        const ck_viscous_line_config *config, const double *initial, double *out,          \
        ck_viscous_line_stats *stats, ck_viscous_line_stage_observer observer, void *context) \
    {                                                                                     \
        return ck_viscous_line_run(config, initial, out, stats, NULL, observer, context,   \
                                   API(_##mode##_stage), valid_viscosity);                 \
    }                                                                                     \
    void API(_##mode##_probe)(                                                            \
        double viscosity, double x_left, double x_right, double previous, double center,  \
        double next, double left, double right, ck_viscous_line_probe_result *out)         \
    {                                                                                     \
        if (out == NULL) {                                                                \
            return;                                                                       \
        }                                                                                 \
        out->parameter_valid = valid_viscosity(viscosity);                                \
        public_reconstruct(viscosity, previous, center, next, &out->trace_left, &out->trace_right); \
        out->flux = public_flux(viscosity, center);                                        \
        mode##_waves(viscosity, left, right, &out->minus, &out->plus);                      \
        out->viscous_flux = public_diffusion(viscosity, x_left, x_right, left, right,        \
                                            &out->interface_state, &out->gradient);        \
    }

VL_ADAPTER(raw)
VL_ADAPTER(guarded)
#undef VL_ADAPTER
#undef API
#undef PIN
#undef VL_JOIN
#undef VL_JOIN_IMPL
