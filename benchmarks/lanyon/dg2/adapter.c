#include "dg2_internal.h"

#define main lanyon_dg2_stub_main
#include "upstream.c"
#undef main

static const linear_advection_2d_coordinates origin = {0.0, 0.0};
static const linear_advection_2d_parameters unit = {1.0, 1.0};

static inline linear_advection_2d_p2_modal_dg_state read_cell(const double *state)
{
    return (linear_advection_2d_p2_modal_dg_state){
        state[0], state[1], state[2], state[3], state[4], state[5], state[6], state[7], state[8]
    };
}

static inline double trace(const double *state, bool axis_y, bool positive, double tangent)
{
    const linear_advection_2d_p2_modal_dg_state modal = read_cell(state);
    linear_advection_2d_p2_modal_dg_reconstruction value;
    if (axis_y) {
        if (positive) {
            linear_advection_2d_p2_modal_dg_y_right_reconstruction(tangent, 1.0, &origin, &unit, &modal, &value);
        } else {
            linear_advection_2d_p2_modal_dg_y_left_reconstruction(tangent, -1.0, &origin, &unit, &modal, &value);
        }
    } else if (positive) {
        linear_advection_2d_p2_modal_dg_x_right_reconstruction(1.0, tangent, &origin, &unit, &modal, &value);
    } else {
        linear_advection_2d_p2_modal_dg_x_left_reconstruction(-1.0, tangent, &origin, &unit, &modal, &value);
    }
    return value.dg_reconstruction_f;
}

static inline double physical_flux(bool axis_y, double speed, double value)
{
    const linear_advection_2d_state point = {value};
    const linear_advection_2d_parameters velocity = {speed, speed};
    linear_advection_2d_flux flux;
    if (axis_y) {
        linear_advection_2d_y_flux(&origin, &velocity, &point, &flux);
    } else {
        linear_advection_2d_x_flux(&origin, &velocity, &point, &flux);
    }
    return flux.flux_f;
}

static inline void read_volume(const linear_advection_2d_p2_modal_dg_volume_integral *input, double *output)
{
    output[0] = input->dg_volume_integral_f_0;
    output[1] = input->dg_volume_integral_f_1;
    output[2] = input->dg_volume_integral_f_2;
    output[3] = input->dg_volume_integral_f_3;
    output[4] = input->dg_volume_integral_f_4;
    output[5] = input->dg_volume_integral_f_5;
    output[6] = input->dg_volume_integral_f_6;
    output[7] = input->dg_volume_integral_f_7;
    output[8] = input->dg_volume_integral_f_8;
}

void lanyon_dg2_raw_volume(const double *weighted_x, const double *weighted_y,
                           double *volume_x, double *volume_y)
{
    /* Probe the pinned volume functions at unit speed and zero coordinates. */
    const linear_advection_2d_p2_modal_dg_state modal_x = read_cell(weighted_x);
    const linear_advection_2d_p2_modal_dg_state modal_y = read_cell(weighted_y);
    linear_advection_2d_p2_modal_dg_volume_integral x, y;
    linear_advection_2d_p2_modal_dg_x_volume_integral(&origin, &unit, &modal_x, &x);
    linear_advection_2d_p2_modal_dg_y_volume_integral(&origin, &unit, &modal_y, &y);
    read_volume(&x, volume_x);
    read_volume(&y, volume_y);
}

#include "dg2_volume.h"
#include "dg2_spatial.inc"

ck_dg2_status lanyon_dg2_faces_solve(const ck_dg2_config *config, const double *initial, double *output,
                                     double *workspace, size_t workspace_values)
{
    return ck_dg2_integrate(config, initial, output, workspace, workspace_values, apply_rhs);
}
