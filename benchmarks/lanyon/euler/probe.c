#define main lanyon_euler_stub_main
#include "upstream.c"
#undef main

static const compressible_euler_2d_coordinates origin = {0.0, 0.0};
static const compressible_euler_2d_parameters gas = {1.4};

static compressible_euler_2d_state state(const double *q)
{
    return (compressible_euler_2d_state){q[0], q[1], q[2], q[3]};
}

static void flux(const compressible_euler_2d_state *u, int axis_y, double *result)
{
    compressible_euler_2d_flux out;
    if (axis_y) {
        compressible_euler_2d_y_flux(&origin, &gas, u, &out);
    } else {
        compressible_euler_2d_x_flux(&origin, &gas, u, &out);
    }
    result[0] = out.flux_rho;
    result[1] = out.flux_momx;
    result[2] = out.flux_momy;
    result[3] = out.flux_energy;
}

static void read_fluctuation(compressible_euler_2d_wave_propagation_fluctuation f, double *out)
{
    out[0] = f.fluctuation_rho;
    out[1] = f.fluctuation_momx;
    out[2] = f.fluctuation_momy;
    out[3] = f.fluctuation_energy;
}

static void read_trace(compressible_euler_2d_minmod_reconstruction s, double *out)
{
    out[0] = s.reconstruction_rho;
    out[1] = s.reconstruction_momx;
    out[2] = s.reconstruction_momy;
    out[3] = s.reconstruction_energy;
}

void lanyon_euler_probe(int axis_y, const double *l, const double *m, const double *r, double *out)
{
    const compressible_euler_2d_state left = state(l), mid = state(m), right = state(r);
    compressible_euler_2d_wave_propagation_fluctuation minus, plus;
    compressible_euler_2d_wave_propagation_speed_family speeds;
    compressible_euler_2d_minmod_reconstruction trace_left, trace_right;
    if (axis_y) {
        compressible_euler_2d_wave_propagation_y_left_fluctuation(&origin, &origin, &left, &right, &gas, &minus);
        compressible_euler_2d_wave_propagation_y_right_fluctuation(&origin, &origin, &left, &right, &gas, &plus);
        compressible_euler_2d_wave_propagation_y_speed_family(&origin, &origin, &left, &right, &gas, &speeds);
        compressible_euler_2d_minmod_y_left_reconstruction(&origin, &origin, &origin, &left, &mid, &right, &gas, &trace_left);
        compressible_euler_2d_minmod_y_right_reconstruction(&origin, &origin, &origin, &left, &mid, &right, &gas, &trace_right);
    } else {
        compressible_euler_2d_wave_propagation_x_left_fluctuation(&origin, &origin, &left, &right, &gas, &minus);
        compressible_euler_2d_wave_propagation_x_right_fluctuation(&origin, &origin, &left, &right, &gas, &plus);
        compressible_euler_2d_wave_propagation_x_speed_family(&origin, &origin, &left, &right, &gas, &speeds);
        compressible_euler_2d_minmod_x_left_reconstruction(&origin, &origin, &origin, &left, &mid, &right, &gas, &trace_left);
        compressible_euler_2d_minmod_x_right_reconstruction(&origin, &origin, &origin, &left, &mid, &right, &gas, &trace_right);
    }
    flux(&left, axis_y, out);
    flux(&right, axis_y, out + 4);
    read_fluctuation(minus, out + 8);
    read_fluctuation(plus, out + 12);
    read_trace(trace_left, out + 16);
    read_trace(trace_right, out + 20);
    out[24] = speeds.speed1;
    out[25] = speeds.speed2;
}

#define CK_EULER_PINNED_COMPONENTS
#define ck_euler_solve lanyon_euler_solve
#include "euler.c"
