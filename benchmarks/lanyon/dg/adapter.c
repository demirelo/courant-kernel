#include "dg1_internal.h"

#if DG_DEGREE == 1
#define DG_COMPONENT(name) linear_advection_1d_p1_modal_dg_ ## name
#define ADAPTER_SOLVE lanyon_dg1_p1_solve
#define main lanyon_dg1_p1_stub_main
#elif DG_DEGREE == 2
#define DG_COMPONENT(name) linear_advection_1d_p2_modal_dg_ ## name
#define ADAPTER_SOLVE lanyon_dg1_p2_solve
#define main lanyon_dg1_p2_stub_main
#else
#error "Compile once per upstream DG degree"
#endif

#include "upstream.c"
#undef main

/* The pinned components ignore position for constant velocity. */
static const linear_advection_1d_coordinates origin = {0.0};

static DG_COMPONENT(state) read_cell(const double *state)
{
#if DG_DEGREE == 1
    return (DG_COMPONENT(state)){state[0], state[1]};
#else
    return (DG_COMPONENT(state)){state[0], state[1], state[2]};
#endif
}

static inline double upwind_face(const DG_COMPONENT(state) *modal,
                                 const linear_advection_1d_parameters *parameters,
                                 bool forward)
{
    DG_COMPONENT(reconstruction) trace;
    if (forward) {
        DG_COMPONENT(x_right_reconstruction)(1.0, &origin, parameters, modal, &trace);
    } else {
        DG_COMPONENT(x_left_reconstruction)(-1.0, &origin, parameters, modal, &trace);
    }
    const linear_advection_1d_state point = {trace.dg_reconstruction_f};
    linear_advection_1d_flux flux;
    linear_advection_1d_x_flux(&origin, parameters, &point, &flux);
    return flux.flux_f;
}

static inline void apply_rhs(const ck_dg1_config *config, const double *state, double *rhs,
                             bool forward)
{
    const size_t stride = DG_DEGREE + 1;
    const size_t cells = config->cells;
    const linear_advection_1d_parameters parameters = {config->speed};
    const double inverse_width = 1.0 / config->cell_width;
    const double scale1 = 3.0 * inverse_width;
#if DG_DEGREE == 2
    const double scale2 = 5.0 * inverse_width;
#endif
    const DG_COMPONENT(state) last = read_cell(state + (forward ? (cells - 1) * stride : 0));
    double incoming = upwind_face(&last, &parameters, forward);
    for (size_t i = 0; i < cells; ++i) {
        const size_t k = (forward ? i : cells - 1 - i) * stride;
        const DG_COMPONENT(state) modal = read_cell(state + k);
        const double outgoing = upwind_face(&modal, &parameters, forward);
        DG_COMPONENT(volume_integral) volume;
        DG_COMPONENT(x_volume_integral)(&origin, &parameters, &modal, &volume);
        const double left = forward ? incoming : outgoing;
        const double right = forward ? outgoing : incoming;
        const double jump = left - right;
        rhs[k] = inverse_width * (volume.dg_volume_integral_f_0 + jump);
        rhs[k + 1] = scale1 * (volume.dg_volume_integral_f_1 - left - right);
#if DG_DEGREE == 2
        rhs[k + 2] = scale2 * (volume.dg_volume_integral_f_2 + jump);
#endif
        incoming = outgoing;
    }
}

static void rhs_positive(const ck_dg1_config *config, const double *state, double *rhs)
{
    apply_rhs(config, state, rhs, true);
}

static void rhs_negative(const ck_dg1_config *config, const double *state, double *rhs)
{
    apply_rhs(config, state, rhs, false);
}

ck_dg1_status ADAPTER_SOLVE(const ck_dg1_config *config, const double *initial,
                            double *output, double *workspace, size_t workspace_values)
{
    if (!config || config->degree != DG_DEGREE) {
        return CK_DG1_INVALID;
    }
    const ck_dg1_rhs rhs = config->speed < 0.0 ? rhs_negative : rhs_positive;
    return ck_dg1_integrate(config, initial, output, workspace, workspace_values, rhs);
}
