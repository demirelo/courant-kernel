#include "public_adapter.h"

#define CK_JOIN_INNER(a, b) a ## b
#define CK_JOIN(a, b) CK_JOIN_INNER(a, b)

#if CK_BURGERS2_PUBLIC_ORDER == 1
#define CK_PUBLIC(name) CK_JOIN(ck_burgers2_public_p1_, name)
#define CK_DG(name) CK_JOIN(inviscid_burgers_2d_p1_modal_dg_, name)
#define CK_RIEMANN(name) CK_JOIN(inviscid_burgers_2d_lax_friedrichs_, name)
#elif CK_BURGERS2_PUBLIC_ORDER == 2
#define CK_PUBLIC(name) CK_JOIN(ck_burgers2_public_p2_, name)
#define CK_DG(name) CK_JOIN(inviscid_burgers_2d_p2_modal_dg_, name)
#define CK_RIEMANN(name) CK_JOIN(inviscid_burgers_2d_p2_dg_, name)
#else
#error "CK_BURGERS2_PUBLIC_ORDER must be 1 or 2"
#endif

#ifndef CK_BURGERS2_PIN
#error "CK_BURGERS2_PIN must name the verified C pin"
#endif

#define main CK_PUBLIC(pin_main)
#include CK_BURGERS2_PIN
#undef main

static const inviscid_burgers_2d_coordinates lower = {.x = 0.25, .y = 0.5};
static const inviscid_burgers_2d_coordinates upper = {.x = 0.5, .y = 0.75};
static const inviscid_burgers_2d_parameters parameters;

static inline CK_DG(state) load_modes(const double *q)
{
    return (CK_DG(state)){
        .dg_state_f_0 = q[0],
        .dg_state_f_1 = q[1],
        .dg_state_f_2 = q[2],
        .dg_state_f_3 = q[3],
#if CK_BURGERS2_PUBLIC_ORDER == 2
        .dg_state_f_4 = q[4],
        .dg_state_f_5 = q[5],
        .dg_state_f_6 = q[6],
        .dg_state_f_7 = q[7],
        .dg_state_f_8 = q[8],
#endif
    };
}

double CK_PUBLIC(trace)(const double *q, int axis, int side, double tangent)
{
    const CK_DG(state) state = load_modes(q);
    CK_DG(reconstruction) out;
    if (axis == 0) {
        if (side < 0)
            CK_DG(x_left_reconstruction)(-1.0, tangent, &lower, &parameters, &state, &out);
        else
            CK_DG(x_right_reconstruction)(1.0, tangent, &upper, &parameters, &state, &out);
    } else {
        if (side < 0)
            CK_DG(y_left_reconstruction)(tangent, -1.0, &lower, &parameters, &state, &out);
        else
            CK_DG(y_right_reconstruction)(tangent, 1.0, &upper, &parameters, &state, &out);
    }
    return out.dg_reconstruction_f;
}

double CK_PUBLIC(face_flux)(int axis, double left, double right)
{
    /* At a simultaneous zero, the continuous LLF numerical flux is zero.
     * The pinned wave representation divides by max(|left|, |right|).
     */
    if (left == 0.0 && right == 0.0)
        return 0.0;
    const inviscid_burgers_2d_state l = {.f = left}, r = {.f = right};
    inviscid_burgers_2d_flux physical;
    CK_RIEMANN(fluctuation) minus;
    if (axis == 0) {
        inviscid_burgers_2d_x_flux(&lower, &parameters, &l, &physical);
        CK_RIEMANN(x_left_fluctuation)(&lower, &upper, &l, &r, &parameters, &minus);
    } else {
        inviscid_burgers_2d_y_flux(&lower, &parameters, &l, &physical);
        CK_RIEMANN(y_left_fluctuation)(&lower, &upper, &l, &r, &parameters, &minus);
    }
    return physical.flux_f + minus.fluctuation_f;
}

void CK_PUBLIC(raw)(int axis, double left, double right, double *out)
{
    const inviscid_burgers_2d_state l = {.f = left}, r = {.f = right};
    inviscid_burgers_2d_flux physical_l, physical_r;
    CK_RIEMANN(speed_family) speeds;
    CK_RIEMANN(wave_family) waves;
    CK_RIEMANN(fluctuation) minus, plus;
    if (axis == 0) {
        inviscid_burgers_2d_x_flux(&lower, &parameters, &l, &physical_l);
        inviscid_burgers_2d_x_flux(&upper, &parameters, &r, &physical_r);
        CK_RIEMANN(x_speed_family)(&lower, &upper, &l, &r, &parameters, &speeds);
        CK_RIEMANN(x_wave_family)(&lower, &upper, &l, &r, &parameters, &waves);
        CK_RIEMANN(x_left_fluctuation)(&lower, &upper, &l, &r, &parameters, &minus);
        CK_RIEMANN(x_right_fluctuation)(&lower, &upper, &l, &r, &parameters, &plus);
    } else {
        inviscid_burgers_2d_y_flux(&lower, &parameters, &l, &physical_l);
        inviscid_burgers_2d_y_flux(&upper, &parameters, &r, &physical_r);
        CK_RIEMANN(y_speed_family)(&lower, &upper, &l, &r, &parameters, &speeds);
        CK_RIEMANN(y_wave_family)(&lower, &upper, &l, &r, &parameters, &waves);
        CK_RIEMANN(y_left_fluctuation)(&lower, &upper, &l, &r, &parameters, &minus);
        CK_RIEMANN(y_right_fluctuation)(&lower, &upper, &l, &r, &parameters, &plus);
    }
    out[CK_BURGERS2_PUBLIC_PHYSICAL_LEFT] = physical_l.flux_f;
    out[CK_BURGERS2_PUBLIC_PHYSICAL_RIGHT] = physical_r.flux_f;
    out[CK_BURGERS2_PUBLIC_SPEED_MINUS] = speeds.speed1;
    out[CK_BURGERS2_PUBLIC_SPEED_PLUS] = speeds.speed2;
    out[CK_BURGERS2_PUBLIC_WAVE_MINUS] = waves.wave1.wave_f;
    out[CK_BURGERS2_PUBLIC_WAVE_PLUS] = waves.wave2.wave_f;
    out[CK_BURGERS2_PUBLIC_FLUCT_MINUS] = minus.fluctuation_f;
    out[CK_BURGERS2_PUBLIC_FLUCT_PLUS] = plus.fluctuation_f;
}

void CK_PUBLIC(volume)(int axis, const double *q, double *out)
{
    const CK_DG(state) state = load_modes(q);
    CK_DG(volume_integral) volume;
    if (axis == 0)
        CK_DG(x_volume_integral)(&lower, &parameters, &state, &volume);
    else
        CK_DG(y_volume_integral)(&lower, &parameters, &state, &volume);
    out[0] = volume.dg_volume_integral_f_0;
    out[1] = volume.dg_volume_integral_f_1;
    out[2] = volume.dg_volume_integral_f_2;
    out[3] = volume.dg_volume_integral_f_3;
#if CK_BURGERS2_PUBLIC_ORDER == 2
    out[4] = volume.dg_volume_integral_f_4;
    out[5] = volume.dg_volume_integral_f_5;
    out[6] = volume.dg_volume_integral_f_6;
    out[7] = volume.dg_volume_integral_f_7;
    out[8] = volume.dg_volume_integral_f_8;
#endif
}

double CK_PUBLIC(value)(const double *q, double xi, double eta)
{
    const CK_DG(state) state = load_modes(q);
    inviscid_burgers_2d_state out;
    CK_DG(evaluate_reference)(xi, eta, &state, &out);
    return out.f;
}
