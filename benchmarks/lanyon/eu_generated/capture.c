#include <fenv.h>

#ifndef CK_EULER_CAPTURE_SOURCE
#define CK_EULER_CAPTURE_SOURCE "euler.c"
#endif
#include CK_EULER_CAPTURE_SOURCE

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   FLT_EVAL_METHOD == 0 && sizeof(double) == sizeof(uint64_t) &&
                   sizeof(ck_euler_state) == VARS * sizeof(double),
               "Euler capture requires packed binary64 fields");

void eu_capture_minmax(double a, double b, double out[3])
{
    out[0] = fmin(a, b);
    out[1] = fmax(a, b);
    out[2] = fmax(0.0, fmin(a, b)) + fmin(0.0, fmax(a, b));
}

static void emit_state(double *out, ck_euler_state state)
{
    memcpy(out, state.q, sizeof(state.q));
}

static void emit_face(double *out, face_state state)
{
    emit_state(out, state.flux);
    out[VARS] = state.speed;
}

static void emit_lf(double *out, face_state left, face_state right)
{
    double speed = 0.0;
    emit_state(out, lax_face(left, right, &speed));
    out[VARS] = speed;
}

static bool admissible(ck_euler_state q)
{
    for (size_t m = 0; m < VARS; ++m) {
        if (!isfinite(q.q[m])) {
            return false;
        }
    }
    return valid(&q, pressure(&q));
}

int eu_capture_component(int axis, const ck_euler_state q[3], double out[57])
{
    if ((axis != 0 && axis != 1) || q == NULL || out == NULL || fegetround() != FE_TONEAREST) {
        return 1;
    }
    const bool y_axis = axis != 0;
    for (size_t i = 0; i < 3; ++i) {
        out[i] = pressure(q + i);
        out[3 + i] = valid(q + i, out[i]);
        if (!admissible(q[i])) {
            return 2;
        }
    }
    ck_euler_state lo, hi;
    raw_traces(q, q + 1, q + 2, y_axis, &lo, &hi);
    emit_state(out + 6, lo);
    emit_state(out + 10, hi);
    out[14] = pressure(&lo);
    out[15] = pressure(&hi);
    out[16] = valid(&lo, out[14]);
    out[17] = valid(&hi, out[15]);
    face_state minus, plus;
    size_t flattened = 0;
    traces(q, q + 1, q + 2, y_axis, &minus, &plus, &flattened);
    out[18] = (double)flattened;
    emit_state(out + 19, minus.conserved);
    emit_face(out + 23, minus);
    emit_state(out + 28, plus.conserved);
    emit_face(out + 32, plus);
    const face_state left = physical(q[0], y_axis, out[0]);
    const face_state right = physical(q[2], y_axis, out[2]);
    emit_face(out + 37, left);
    emit_face(out + 42, right);
    emit_lf(out + 47, left, right);
    emit_lf(out + 52, minus, plus);
    return 0;
}

/* Write the x rate, then the x plus y rate, then the raw worker reductions. */
int eu_capture_sweeps(size_t nx, size_t ny, const ck_euler_state *q, ck_euler_state *rates, double stats[12])
{
    if (nx == 0 || ny == 0 || nx > SIZE_MAX / ny / 2 / sizeof(*rates) ||
        nx > SIZE_MAX / sizeof(face_state) || q == NULL || rates == NULL || stats == NULL ||
        fegetround() != FE_TONEAREST) {
        return 1;
    }
    const size_t cells = nx * ny;
    for (size_t i = 0; i < cells; ++i) {
        if (!admissible(q[i])) {
            return 2;
        }
    }
    face_state *y_upwind = malloc(nx * sizeof(*y_upwind));
    ck_euler_state *y_in = malloc(nx * sizeof(*y_in));
    if (y_upwind == NULL || y_in == NULL) {
        free(y_upwind);
        free(y_in);
        return 3;
    }
    sweep pass = {.nx = nx, .ny = ny, .workers = 1, .state = q, .rate = rates + cells,
                  .y_inc = y_in, .y_upwind = y_upwind};
    sweep_x(&pass, 0);
    memcpy(rates, pass.rate, cells * sizeof(*rates));
    stats[2] = (double)pass.stats[0].flattened;
    sweep_y(&pass, 0);
    stats[0] = pass.stats[0].speeds[0];
    stats[1] = pass.stats[0].speeds[1];
    stats[3] = (double)pass.stats[0].flattened;
    memcpy(stats + 4, pass.stats[0].boundary, sizeof(pass.stats[0].boundary));
    free(y_in);
    free(y_upwind);
    return 0;
}
