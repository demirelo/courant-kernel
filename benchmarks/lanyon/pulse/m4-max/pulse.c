/* Generated from the Courant Kernel typed pulse graph. */
#include "wave1_internal.h"

#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>

_Static_assert(CHAR_BIT == 8 && sizeof(double) == 8 && FLT_RADIX == 2 &&
               DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 && DBL_MIN_EXP == -1021 &&
               FLT_EVAL_METHOD == 0, "pulse requires binary64 operations");

typedef struct {
    size_t steps;
    double dx, dt, scale, c, predictor, positive_speed, negative_speed;
} ck_pulse_plan_values;


typedef struct {
    double dx;
    double steps;
} pulse_schedule;

static inline pulse_schedule pulse_eval_schedule(size_t v_n, double v_velocity, double v_final_time, double v_target_cfl)
{
    /* schedule.one */
    const double v_one = 1.0;
    /* schedule.n_scalar */
    const double v_n_scalar = (double)v_n;
    /* schedule.dx */
    const double v_dx = v_one / v_n_scalar;
    /* schedule.speed */
    const double v_speed = fabs(v_velocity);
    /* schedule.frequency */
    const double v_frequency = v_speed / v_dx;
    /* schedule.total */
    const double v_total = v_frequency * v_final_time;
    /* schedule.requested */
    const double v_requested = v_total / v_target_cfl;
    /* schedule.rounded */
    const double v_rounded = ceil(v_requested);
    /* schedule.steps */
    const double v_steps = fmax(v_one, v_rounded);
    return (pulse_schedule){.dx = v_dx, .steps = v_steps};
}

typedef struct {
    double dt;
    double scale;
    double c;
} pulse_step_plan;

static inline pulse_step_plan pulse_eval_step_plan(double v_dx, double v_steps, double v_velocity, double v_final_time)
{
    /* step_plan.dt */
    const double v_dt = v_final_time / v_steps;
    /* step_plan.scale */
    const double v_scale = v_dt / v_dx;
    /* step_plan.speed */
    const double v_speed = fabs(v_velocity);
    /* step_plan.c */
    const double v_c = v_speed * v_scale;
    return (pulse_step_plan){.dt = v_dt, .scale = v_scale, .c = v_c};
}

typedef struct {
    bool retry;
    double incremented_steps;
} pulse_retry_plan;

static inline pulse_retry_plan pulse_eval_retry_plan(double v_c, double v_steps)
{
    /* retry_plan.one */
    const double v_one = 1.0;
    /* retry_plan.retry */
    const bool v_retry = v_c > v_one;
    /* retry_plan.incremented_steps */
    const double v_incremented_steps = v_steps + v_one;
    return (pulse_retry_plan){.retry = v_retry, .incremented_steps = v_incremented_steps};
}

typedef struct {
    double predictor;
    double positive_speed;
    double negative_speed;
} pulse_finish_plan;

static inline pulse_finish_plan pulse_eval_finish_plan(double v_c, double v_velocity)
{
    /* finish_plan.one */
    const double v_one = 1.0;
    /* finish_plan.predictor */
    const double v_predictor = v_one - v_c;
    /* finish_plan.zero */
    const double v_zero = 0.0;
    /* finish_plan.positive_speed */
    const double v_positive_speed = fmax(v_velocity, v_zero);
    /* finish_plan.negative_speed */
    const double v_negative_speed = fmin(v_velocity, v_zero);
    return (pulse_finish_plan){.predictor = v_predictor, .positive_speed = v_positive_speed, .negative_speed = v_negative_speed};
}

static inline void pulse_reconstruct(double v_q_prev, double v_q, double v_q_next, double v_predictor, double *out_left, double *out_right)
{
    /* reconstruct.a */
    const double v_a = v_q - v_q_prev;
    /* reconstruct.b */
    const double v_b = v_q_next - v_q;
    /* reconstruct.a_lt_b */
    const bool v_a_lt_b = v_a < v_b;
    /* reconstruct.lo */
    const double v_lo = v_a_lt_b ? v_a : v_b;
    /* reconstruct.a_gt_b */
    const bool v_a_gt_b = v_a > v_b;
    /* reconstruct.hi */
    const double v_hi = v_a_gt_b ? v_a : v_b;
    /* reconstruct.zero */
    const double v_zero = 0.0;
    /* reconstruct.lo_pos */
    const bool v_lo_pos = v_lo > v_zero;
    /* reconstruct.hi_neg */
    const bool v_hi_neg = v_hi < v_zero;
    /* reconstruct.nonnegative */
    const double v_nonnegative = v_lo_pos ? v_lo : v_zero;
    /* reconstruct.nonpositive */
    const double v_nonpositive = v_hi_neg ? v_hi : v_zero;
    /* reconstruct.slope */
    const double v_slope = v_nonnegative + v_nonpositive;
    /* reconstruct.half */
    const double v_half = 0.5;
    /* reconstruct.factor */
    const double v_factor = v_half * v_predictor;
    /* reconstruct.offset */
    const double v_offset = v_factor * v_slope;
    /* reconstruct.left */
    const double v_left = v_q - v_offset;
    /* reconstruct.right */
    const double v_right = v_q + v_offset;
    *out_left = v_left;
    *out_right = v_right;
}

static inline void pulse_waves(double v_right_here, double v_left_next, double v_negative_speed, double v_positive_speed, double *out_left_wave, double *out_right_wave)
{
    /* waves.jump */
    const double v_jump = v_left_next - v_right_here;
    /* waves.left_wave */
    const double v_left_wave = v_negative_speed * v_jump;
    /* waves.right_wave */
    const double v_right_wave = v_positive_speed * v_jump;
    *out_left_wave = v_left_wave;
    *out_right_wave = v_right_wave;
}

static inline void pulse_update(double v_q, double v_right_wave_previous, double v_left_wave_here, double v_left_here, double v_right_here, double v_scale, double v_velocity, double *out_next)
{
    /* update.trace_jump */
    const double v_trace_jump = v_right_here - v_left_here;
    /* update.volume */
    const double v_volume = v_velocity * v_trace_jump;
    /* update.incoming */
    const double v_incoming = v_right_wave_previous + v_left_wave_here;
    /* update.combined */
    const double v_combined = v_incoming + v_volume;
    /* update.delta */
    const double v_delta = v_scale * v_combined;
    /* update.next */
    const double v_next = v_q - v_delta;
    *out_next = v_next;
}

void ck_pulse_update(ck_wave1_plan *p, const double *restrict q, double *restrict next)
{
    const size_t n = p->n;
    double *restrict left = p->left;
    double *restrict right = p->right;
    double *restrict left_wave = p->left_wave;
    double *restrict right_wave = p->right_wave;

    pulse_reconstruct(q[n-1], q[0], q[1], p->predictor, &left[0], &right[0]);
    for (size_t i = 1; i < n-1; ++i) {
        pulse_reconstruct(q[i-1], q[i], q[i+1], p->predictor, &left[i], &right[i]);
    }
    pulse_reconstruct(q[n-2], q[n-1], q[0], p->predictor, &left[n-1], &right[n-1]);
    for (size_t i = 0; i < n-1; ++i) {
        pulse_waves(right[i], left[i+1], p->negative_speed, p->positive_speed, &left_wave[i], &right_wave[i]);
    }
    pulse_waves(right[n-1], left[0], p->negative_speed, p->positive_speed, &left_wave[n-1], &right_wave[n-1]);

    pulse_update(q[0], right_wave[n-1], left_wave[0], left[0], right[0], p->scale, p->velocity, &next[0]);
    for (size_t i = 1; i < n; ++i) {
        pulse_update(q[i], right_wave[i-1], left_wave[i], left[i], right[i], p->scale, p->velocity, &next[i]);
    }
}

/* Compare the exact product of the first two stored nonnegative doubles
 * with the third. No rounded binary64 product participates in the decision. */
static bool pulse_product_le(double a, double b, double limit)
{
    if (a == 0.0 || b == 0.0) {
        return true;
    }
    int ea, eb, ec;
    const uint64_t ma = (uint64_t)ldexp(frexp(a, &ea), 53);
    const uint64_t mb = (uint64_t)ldexp(frexp(b, &eb), 53);
    const uint64_t mc = (uint64_t)ldexp(frexp(limit, &ec), 53);
    const uint64_t mask = UINT64_C(0xffffffff);
    const uint64_t a0 = ma & mask, a1 = ma >> 32, b0 = mb & mask, b1 = mb >> 32;
    const uint64_t lo_base = a0 * b0;
    const uint64_t cross = a1 * b0 + a0 * b1;
    const uint64_t lo = lo_base + (cross << 32);
    const uint64_t hi = a1 * b1 + (cross >> 32) + (lo < lo_base);
    const bool full_width = hi >= (UINT64_C(1) << 41);
    const int product_exponent = ea + eb - (full_width ? 0 : 1);
    if (product_exponent != ec) {
        return product_exponent < ec;
    }
    const unsigned shift = full_width ? 53 : 52;
    const uint64_t limit_hi = mc >> (64 - shift);
    const uint64_t limit_lo = mc << shift;
    return hi < limit_hi || (hi == limit_hi && lo <= limit_lo);
}

static bool pulse_count_valid(double steps)
{
    return isfinite(steps) && steps >= 1.0 && steps <= 0x1p53 &&
           steps < (double)SIZE_MAX && floor(steps) == steps;
}

ck_wave1_status ck_pulse_plan_eval(const ck_wave1_config *cfg, ck_pulse_plan_values *out)
{
    if (cfg == NULL || out == NULL || fegetround() != FE_TONEAREST ||
        cfg->cells < 3 || cfg->cells > UINT64_C(9007199254740992) ||
        cfg->cells > (SIZE_MAX - sizeof(ck_wave1_plan)) / (6 * sizeof(double))) {
        return CK_WAVE1_INVALID;
    }
    if (!isfinite(cfg->length) || !isfinite(cfg->velocity) ||
        !isfinite(cfg->final_time) || !isfinite(cfg->cfl)) {
        return CK_WAVE1_NONFINITE;
    }
    if (cfg->length != 1.0 || cfg->final_time <= 0.0 || cfg->cfl <= 0.0 || cfg->cfl >= 1.0) {
        return CK_WAVE1_INVALID;
    }
    const pulse_schedule schedule = pulse_eval_schedule(cfg->cells, cfg->velocity, cfg->final_time, cfg->cfl);
    double steps = schedule.steps;
    if (!pulse_count_valid(steps) || !isfinite(schedule.dx) || schedule.dx <= 0.0) {
        return CK_WAVE1_INVALID;
    }
    pulse_step_plan values = pulse_eval_step_plan(schedule.dx, steps, cfg->velocity, cfg->final_time);
    const pulse_retry_plan decision = pulse_eval_retry_plan(values.c, steps);
    if (decision.retry) {
        if (steps >= 0x1p53) {
            return CK_WAVE1_INVALID;
        }
        steps = decision.incremented_steps;
        if (!pulse_count_valid(steps)) {
            return CK_WAVE1_INVALID;
        }
        values = pulse_eval_step_plan(schedule.dx, steps, cfg->velocity, cfg->final_time);
    }
    const double speed = fabs(cfg->velocity);
    if (!isfinite(values.dt) || values.dt <= 0.0 || !isfinite(values.scale) ||
        values.scale <= 0.0 || !(values.c >= 0.0 && values.c <= 1.0) ||
        !pulse_product_le(speed, values.dt, schedule.dx) ||
        !pulse_product_le(speed, values.scale, 1.0)) {
        return CK_WAVE1_INVALID;
    }
    const pulse_finish_plan finish = pulse_eval_finish_plan(values.c, cfg->velocity);
    *out = (ck_pulse_plan_values){(size_t)steps, schedule.dx, values.dt, values.scale,
                                  values.c, finish.predictor, finish.positive_speed, finish.negative_speed};
    return CK_WAVE1_OK;
}

ck_wave1_status ck_pulse_plan_create(const ck_wave1_config *cfg, ck_wave1_plan **out)
{
    if (out == NULL) {
        return CK_WAVE1_INVALID;
    }
    *out = NULL;
    ck_pulse_plan_values values;
    const ck_wave1_status status = ck_pulse_plan_eval(cfg, &values);
    if (status != CK_WAVE1_OK) {
        return status;
    }

    const size_t n = cfg->cells;
    ck_wave1_plan *p = malloc(sizeof(*p) + 6 * n * sizeof(double));
    if (p == NULL) {
        return CK_WAVE1_ALLOC;
    }
    p->info = (ck_wave1_info){values.steps, values.dx, values.dt};
    p->n = n;
    p->velocity = cfg->velocity;
    p->positive_speed = values.positive_speed;
    p->negative_speed = values.negative_speed;
    p->scale = values.scale;
    p->predictor = values.predictor;
    p->update = ck_pulse_update;
    p->left = p->storage;
    p->right = p->left + n;
    p->left_wave = p->right + n;
    p->right_wave = p->left_wave + n;
    p->work[0] = p->right_wave + n;
    p->work[1] = p->work[0] + n;
    *out = p;
    return CK_WAVE1_OK;
}

#ifdef CK_PULSE_MAIN
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <string.h>

static bool pulse_parse_count(const char *text, size_t *count)
{
    char *end;
    errno = 0;
    const uintmax_t value = strtoumax(text, &end, 10);
    if (text[0] < '0' || text[0] > '9' || text == end || *end != '\0' || errno || value > SIZE_MAX) {
        return false;
    }
    *count = (size_t)value;
    return true;
}

static bool pulse_parse_double(const char *text, double *value)
{
    char *end;
    errno = 0;
    const double parsed = strtod(text, &end);
    if (text == end || *end != '\0' || !isfinite(parsed) || (parsed == 0.0 && errno == ERANGE)) {
        return false;
    }
    *value = parsed;
    return true;
}

static bool pulse_read_field(FILE *file, size_t n, double *field)
{
    for (size_t i = 0; i < n; ++i) {
        unsigned char bytes[8];
        if (fread(bytes, 1, sizeof(bytes), file) != sizeof(bytes)) {
            return false;
        }
        uint64_t bits = 0;
        for (unsigned j = 0; j < 8; ++j) {
            bits |= (uint64_t)bytes[j] << (8 * j);
        }
        memcpy(&field[i], &bits, sizeof(bits));
        if (!isfinite(field[i])) {
            return false;
        }
    }
    return fgetc(file) == EOF && !ferror(file);
}

static bool pulse_write_field(FILE *file, size_t n, const double *field)
{
    for (size_t i = 0; i < n; ++i) {
        uint64_t bits;
        memcpy(&bits, &field[i], sizeof(bits));
        unsigned char bytes[8];
        for (unsigned j = 0; j < 8; ++j) {
            bytes[j] = (unsigned char)(bits >> (8 * j));
        }
        if (fwrite(bytes, 1, sizeof(bytes), file) != sizeof(bytes)) {
            return false;
        }
    }
    return true;
}

int main(int argc, char **argv)
{
    ck_wave1_config cfg = {.length = 1.0};
    if (argc != 7 || !pulse_parse_count(argv[1], &cfg.cells) ||
        !pulse_parse_double(argv[2], &cfg.velocity) || !pulse_parse_double(argv[3], &cfg.final_time) ||
        !pulse_parse_double(argv[4], &cfg.cfl)) {
        fputs("usage: pulse N VELOCITY T TARGET INITIAL.bin TRACE.bin\n", stderr);
        return EXIT_FAILURE;
    }

    ck_pulse_plan_values values;
    ck_wave1_plan *plan;
    if (ck_pulse_plan_eval(&cfg, &values) != CK_WAVE1_OK || ck_pulse_plan_create(&cfg, &plan) != CK_WAVE1_OK) {
        fputs("invalid pulse plan or allocation failure\n", stderr);
        return EXIT_FAILURE;
    }

    const size_t n = cfg.cells;
    double *field = malloc(n * sizeof(double));
    double *next = malloc(n * sizeof(double));
    FILE *input = fopen(argv[5], "rb");
    bool ok = input != NULL && field != NULL && next != NULL && pulse_read_field(input, n, field);
    if (input != NULL && fclose(input) != 0) {
        ok = false;
    }
    FILE *trace = ok ? fopen(argv[6], "wbx") : NULL;
    if (trace != NULL) {
        ok = pulse_write_field(trace, n, field);
        for (size_t k = 0; ok && k < values.steps; ++k) {
            ok = ck_wave1_step(plan, field, next) == CK_WAVE1_OK && pulse_write_field(trace, n, next);
            double *old = field;
            field = next;
            next = old;
        }
        if (fclose(trace) != 0) {
            ok = false;
        }
        if (!ok) {
            (void)remove(argv[6]);
        }
    } else {
        ok = false;
    }

    free(next);
    free(field);
    ck_wave1_plan_destroy(plan);
    if (!ok) {
        fputs("could not read the field or write the pulse trace\n", stderr);
        return EXIT_FAILURE;
    }
    printf("%zu %a %a %a %a %a %a %a\n", values.steps, values.dx, values.dt, values.scale,
           values.c, values.predictor, values.positive_speed, values.negative_speed);
    return EXIT_SUCCESS;
}
#endif
