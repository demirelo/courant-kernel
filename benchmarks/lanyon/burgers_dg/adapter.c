#include "burgers_dg_internal.h"

#define DG_SYMBOL_(p, name) inviscid_burgers_1d_p##p##_##name
#define DG_SYMBOL(p, name) DG_SYMBOL_(p, name)
#define PIN(name) DG_SYMBOL(DEGREE, name)
#define ADAPTER_SYMBOL_(p, name) ck_burgers_dg_pin##p##_##name
#define ADAPTER_SYMBOL(p, name) ADAPTER_SYMBOL_(p, name)
#define ADAPTER(name) ADAPTER_SYMBOL(DEGREE, name)

#define main ADAPTER(driver_stub)
#if DEGREE == 1
#include "inviscid_burgers_1d_dg_p1.c"
#elif DEGREE == 2
#include "inviscid_burgers_1d_dg_p2.c"
#else
#error "Unsupported degree"
#endif
#undef main

static PIN(modal_dg_state) pinned_cell(ck_burgers_dg_cell q)
{
#if DEGREE == 1
    return (PIN(modal_dg_state)){q.mode[0], q.mode[1]};
#else
    return (PIN(modal_dg_state)){q.mode[0], q.mode[1], q.mode[2]};
#endif
}

static double pinned_trace(int degree, ck_burgers_dg_cell q, int side)
{
    (void)degree;
    const inviscid_burgers_1d_coordinates x = {0};
    const inviscid_burgers_1d_parameters parameters = {};
    const PIN(modal_dg_state) state = pinned_cell(q);
    PIN(modal_dg_reconstruction) reconstruction;
    if (side < 0) {
        PIN(modal_dg_x_left_reconstruction)(-1, &x, &parameters, &state, &reconstruction);
    } else {
        PIN(modal_dg_x_right_reconstruction)(1, &x, &parameters, &state, &reconstruction);
    }
    return reconstruction.dg_reconstruction_f;
}

static ck_burgers_dg_cell pinned_volume(int degree, ck_burgers_dg_cell q)
{
    (void)degree;
    const inviscid_burgers_1d_coordinates x = {0};
    const inviscid_burgers_1d_parameters parameters = {};
    const PIN(modal_dg_state) state = pinned_cell(q);
    PIN(modal_dg_volume_integral) integral;
    PIN(modal_dg_x_volume_integral)(&x, &parameters, &state, &integral);
    return (ck_burgers_dg_cell){{integral.dg_volume_integral_f_0, integral.dg_volume_integral_f_1,
#if DEGREE == 1
        0
#else
        integral.dg_volume_integral_f_2
#endif
    }};
}

static double pinned_flux(double left, double right)
{
    if (left == 0 && right == 0) {
        return 0;
    }
    const inviscid_burgers_1d_coordinates x = {0};
    const inviscid_burgers_1d_parameters parameters = {};
    const inviscid_burgers_1d_state u_left = {left}, u_right = {right};
    inviscid_burgers_1d_flux physical;
    PIN(dg_fluctuation) wave;
    inviscid_burgers_1d_x_flux(&x, &parameters, &u_left, &physical);
    PIN(dg_x_left_fluctuation)(&x, &x, &u_left, &u_right, &parameters, &wave);
    return physical.flux_f + wave.fluctuation_f;
}

static const burgers_dg_components pinned = {pinned_trace, pinned_flux, pinned_volume};

ck_burgers_dg_status ADAPTER(solve)(ck_burgers_dg_config config,
                                  const ck_burgers_dg_cell *initial,
                                  ck_burgers_dg_cell *out, ck_burgers_dg_stats *stats)
{
    if (config.degree != DEGREE) {
        return CK_BURGERS_DG_INVALID;
    }
    return burgers_dg_solve_with(config, &pinned, initial, out, stats);
}

double ADAPTER(residual)(ck_burgers_dg_config config, const ck_burgers_dg_cell *q,
                         ck_burgers_dg_cell *rhs)
{
    return burgers_dg_residual(config, &pinned, q, rhs);
}

void ADAPTER(probe)(const ck_burgers_dg_cell *q, double left, double right, double *out)
{
    const inviscid_burgers_1d_coordinates x = {0};
    const inviscid_burgers_1d_parameters parameters = {};
    const inviscid_burgers_1d_state u_left = {left}, u_right = {right};
    inviscid_burgers_1d_flux f_left, f_right;
    PIN(dg_fluctuation) wave_left, wave_right;
    inviscid_burgers_1d_x_flux(&x, &parameters, &u_left, &f_left);
    inviscid_burgers_1d_x_flux(&x, &parameters, &u_right, &f_right);
    PIN(dg_x_left_fluctuation)(&x, &x, &u_left, &u_right, &parameters, &wave_left);
    PIN(dg_x_right_fluctuation)(&x, &x, &u_left, &u_right, &parameters, &wave_right);
    const ck_burgers_dg_cell integral = pinned_volume(DEGREE, *q);
    out[0] = f_left.flux_f;
    out[1] = f_right.flux_f;
    out[2] = wave_left.fluctuation_f;
    out[3] = wave_right.fluctuation_f;
    out[4] = pinned_trace(DEGREE, *q, -1);
    out[5] = pinned_trace(DEGREE, *q, 1);
    out[6] = integral.mode[0];
    out[7] = integral.mode[1];
    out[8] = integral.mode[2];
    out[9] = pinned_flux(left, right);
}

#if DEGREE == 1
double ck_burgers_dg_native_residual(ck_burgers_dg_config config, const ck_burgers_dg_cell *q,
                                     ck_burgers_dg_cell *rhs)
{
    return burgers_dg_residual(config, &burgers_dg_native, q, rhs);
}
#endif
