/* Test-only access to the production face flux and retry driver. */
#include "mhd2.c"

void ck_mhd2_audit_physical(const ck_mhd2_state *state, int axis, double *speed,
                            ck_mhd2_state *flux)
{
    const mhd2_face face = mhd2_physical(*state, axis != 0, mhd2_primitives(state));
    *speed = face.speed;
    *flux = face.flux;
}

void ck_mhd2_audit_face(const ck_mhd2_state *states, int axis, double *speed,
                        ck_mhd2_state fluctuations[2])
{
    const bool y = axis != 0;
    const mhd2_face left = mhd2_physical(states[0], y, mhd2_primitives(states));
    const mhd2_face right = mhd2_physical(states[1], y, mhd2_primitives(states + 1));
    mhd2_stats stats = {0};
    *speed = 0.0;
    const ck_mhd2_state face = mhd2_lf(left, right, speed, &stats);
    for (size_t i = 0; i < CK_MHD2_COMPONENTS; ++i) {
        fluctuations[0].q[i] = face.q[i] - left.flux.q[i];
        fluctuations[1].q[i] = right.flux.q[i] - face.q[i];
    }
}

ck_mhd2_status ck_mhd2_audit_attempts(const ck_mhd2_state *initial, double dt, ck_mhd2_state *out,
                                    ck_mhd2_report *report)
{
    enum { n = 5, cells = n * n };
    ck_mhd2_state current[cells], middle[cells], next[cells], rate[cells], y_faces[2 * n];
    mhd2_face traces[2 * n];
    memcpy(current, initial, sizeof(current));
    mhd2_sweep work = {.n = n, .workers = 1, .rate = rate, .y_first_face = y_faces,
                        .y_incoming = y_faces + n, .y_first_trace = traces, .y_previous = traces + n};
    *report = (ck_mhd2_report){.workers = 1, .min_density = INFINITY, .min_pressure = INFINITY};
    return mhd2_advance(&work, current, middle, next, dt, out, report, NULL, NULL);
}
