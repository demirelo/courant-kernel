/* This file is included by the solver only in the pinned C probe translation unit. */

static inline face_state physical(ck_euler_state conserved, bool y_axis, double p)
{
    (void)p;
    const compressible_euler_2d_state modal = state(conserved.q);
    face_state result;
    result.conserved = conserved;
    flux(&modal, y_axis, result.flux.q);
    compressible_euler_2d_wavespeed speeds;
    if (y_axis) {
        compressible_euler_2d_y_wavespeed(&origin, &gas, &modal, &speeds);
    } else {
        compressible_euler_2d_x_wavespeed(&origin, &gas, &modal, &speeds);
    }
    result.speed = fmax(fabs(speeds.mu1), fabs(speeds.mu4));
    return result;
}

static inline void raw_traces(const ck_euler_state *left, const ck_euler_state *center,
                              const ck_euler_state *right, bool y_axis,
                              ck_euler_state *lo, ck_euler_state *hi)
{
    const compressible_euler_2d_state l = state(left->q), mid = state(center->q), r = state(right->q);
    compressible_euler_2d_minmod_reconstruction trace_left, trace_right;
    if (y_axis) {
        compressible_euler_2d_minmod_y_left_reconstruction(&origin, &origin, &origin, &l, &mid, &r, &gas, &trace_left);
        compressible_euler_2d_minmod_y_right_reconstruction(&origin, &origin, &origin, &l, &mid, &r, &gas, &trace_right);
    } else {
        compressible_euler_2d_minmod_x_left_reconstruction(&origin, &origin, &origin, &l, &mid, &r, &gas, &trace_left);
        compressible_euler_2d_minmod_x_right_reconstruction(&origin, &origin, &origin, &l, &mid, &r, &gas, &trace_right);
    }
    read_trace(trace_left, lo->q);
    read_trace(trace_right, hi->q);
}
