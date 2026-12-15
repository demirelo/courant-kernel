#define _POSIX_C_SOURCE 200809L
#include "mhd2_flux.h"

#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(__APPLE__)
#include <dispatch/dispatch.h>
#endif

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 &&
                   FLT_EVAL_METHOD == 0, "CK MHD2 requires binary64 operations");

enum { MHD2_MAX_WORKERS = 64, MHD2_MAX_RETRIES = 12, MHD2_MAX_STEPS = 200000 };

typedef struct { ck_mhd2_state q, flux; double speed; } mhd2_face;
typedef struct {
    double speeds[2];
    double min_density, min_pressure;
    size_t flattened;
    ck_mhd2_status status;
} mhd2_stats;
typedef struct {
    size_t n, workers;
    const ck_mhd2_state *state, *base;
    ck_mhd2_state *rate, *output, *y_first_face, *y_incoming;
    mhd2_face *y_first_trace, *y_previous;
    double dt;
    mhd2_stats stats[MHD2_MAX_WORKERS];
} mhd2_sweep;

#if defined(CK_MHD2_PINNED_COMPONENTS)
#include "mhd2_pinned.inc"
#define mhd2_selected_flux mhd2_pinned_flux
#define mhd2_selected_traces mhd2_pinned_traces
#else
#define mhd2_selected_flux mhd2_native_flux
#define mhd2_selected_traces mhd2_native_traces
#endif

static inline ck_mhd2_status mhd2_classify(const ck_mhd2_state *u, mhd2_primitive v)
{
    if (u->q[CK_MHD2_RHO] <= 0.0) {
        for (size_t k = 0; k < CK_MHD2_COMPONENTS; ++k) {
            if (!isfinite(u->q[k])) {
                return CK_MHD2_NONFINITE;
            }
        }
        return CK_MHD2_INADMISSIBLE;
    }
    if (!mhd2_represents_finite(u, v)) {
        return CK_MHD2_NONFINITE;
    }
    return mhd2_positive(u, v) ? CK_MHD2_OK : CK_MHD2_INADMISSIBLE;
}

static inline mhd2_face mhd2_physical(ck_mhd2_state q, bool y, mhd2_primitive v)
{
    mhd2_face result = {q, mhd2_selected_flux(&q, y, v), mhd2_standard_speed(&q, y, v)};
    /* Both flux providers supply the unit-speed cleaning flux. */
    result.flux.q[CK_MHD2_PSI] *= MHD2_CH * MHD2_CH;
    return result;
}

static inline void mhd2_traces(const ck_mhd2_state *left, const ck_mhd2_state *center,
                              const ck_mhd2_state *right, bool y, mhd2_face *minus,
                              mhd2_face *plus, mhd2_stats *stats)
{
    ck_mhd2_state lo, hi;
    mhd2_selected_traces(left, center, right, y, &lo, &hi);
    mhd2_primitive a = mhd2_primitives(&lo), b = mhd2_primitives(&hi);
    const ck_mhd2_status low = mhd2_classify(&lo, a), high = mhd2_classify(&hi, b);
    if (low != CK_MHD2_OK || high != CK_MHD2_OK) {
        if (low == CK_MHD2_NONFINITE || high == CK_MHD2_NONFINITE) {
            stats->status = CK_MHD2_NONFINITE;
        }
        lo = hi = *center;
        a = b = mhd2_primitives(center);
        ++stats->flattened;
    }
    *minus = mhd2_physical(lo, y, a);
    *plus = mhd2_physical(hi, y, b);
}

static inline ck_mhd2_state mhd2_lf(mhd2_face left, mhd2_face right, double *largest,
                                   mhd2_stats *stats)
{
    const double speed = fmax(left.speed, right.speed);
    if (!isfinite(left.speed) || !isfinite(right.speed)) {
        stats->status = CK_MHD2_NONFINITE;
    }
    if (speed > *largest) {
        *largest = speed;
    }
    ck_mhd2_state face;
    for (size_t m = 0; m < CK_MHD2_COMPONENTS; ++m) {
        const double jump = right.q.q[m] - left.q.q[m];
        face.q[m] = 0.5 * ((left.flux.q[m] + right.flux.q[m]) - speed * jump);
    }
    return face;
}

static inline void mhd2_x_rate(ck_mhd2_state *out, ck_mhd2_state left, ck_mhd2_state right,
                               double width_inverse)
{
    for (size_t m = 0; m < CK_MHD2_COMPONENTS; ++m) {
        out->q[m] = width_inverse * (left.q[m] - right.q[m]);
    }
}

static inline void mhd2_y_rate(ck_mhd2_state *out, ck_mhd2_state left, ck_mhd2_state right,
                               double width_inverse)
{
    for (size_t m = 0; m < CK_MHD2_COMPONENTS; ++m) {
        out->q[m] += width_inverse * (left.q[m] - right.q[m]);
    }
}

static void mhd2_sweep_x(void *opaque, size_t worker)
{
    mhd2_sweep *s = opaque;
    const size_t n = s->n;
    const size_t begin = n * worker / s->workers;
    const size_t end = n * (worker + 1) / s->workers;
    mhd2_stats *stats = &s->stats[worker];
    double speed = 0.0;
    for (size_t y = begin; y < end; ++y) {
        const ck_mhd2_state *row = s->state + y * n;
        ck_mhd2_state *rate = s->rate + y * n;
        mhd2_face first_minus, previous, minus, plus;
        mhd2_traces(row + n - 1, row, row + 1, false, &first_minus, &previous, stats);
        mhd2_traces(row, row + 1, row + 2, false, &minus, &plus, stats);
        const ck_mhd2_state first_face = mhd2_lf(previous, minus, &speed, stats);
        ck_mhd2_state incoming = first_face;
        previous = plus;
        for (size_t x = 2; x < n; ++x) {
            const size_t after = x + 1 == n ? 0 : x + 1;
            mhd2_traces(row + x - 1, row + x, row + after, false, &minus, &plus, stats);
            const ck_mhd2_state face = mhd2_lf(previous, minus, &speed, stats);
            mhd2_x_rate(rate + x - 1, incoming, face, (double)n);
            incoming = face;
            previous = plus;
        }
        const ck_mhd2_state wrap = mhd2_lf(previous, first_minus, &speed, stats);
        mhd2_x_rate(rate + n - 1, incoming, wrap, (double)n);
        mhd2_x_rate(rate, wrap, first_face, (double)n);
    }
    stats->speeds[0] = speed;
}

static void mhd2_sweep_y(void *opaque, size_t worker)
{
    mhd2_sweep *s = opaque;
    const size_t n = s->n;
    const size_t begin = n * worker / s->workers;
    const size_t end = n * (worker + 1) / s->workers;
    mhd2_stats *stats = &s->stats[worker];
    double speed = 0.0;
    for (size_t x = begin; x < end; ++x) {
        const ck_mhd2_state *point = s->state + x;
        mhd2_face minus, plus;
        mhd2_traces(point + (n - 1) * n, point, point + n, true, &s->y_first_trace[x],
                    &s->y_previous[x], stats);
        mhd2_traces(point, point + n, point + 2 * n, true, &minus, &plus, stats);
        s->y_first_face[x] = mhd2_lf(s->y_previous[x], minus, &speed, stats);
        s->y_incoming[x] = s->y_first_face[x];
        s->y_previous[x] = plus;
    }
    for (size_t y = 2; y < n; ++y) {
        const ck_mhd2_state *row = s->state + y * n;
        const ck_mhd2_state *after = y + 1 == n ? s->state : row + n;
        ck_mhd2_state *rate = s->rate + (y - 1) * n;
        for (size_t x = begin; x < end; ++x) {
            mhd2_face minus, plus;
            mhd2_traces(row - n + x, row + x, after + x, true, &minus, &plus, stats);
            const ck_mhd2_state face = mhd2_lf(s->y_previous[x], minus, &speed, stats);
            mhd2_y_rate(rate + x, s->y_incoming[x], face, (double)n);
            s->y_incoming[x] = face;
            s->y_previous[x] = plus;
        }
    }
    for (size_t x = begin; x < end; ++x) {
        const ck_mhd2_state wrap = mhd2_lf(s->y_previous[x], s->y_first_trace[x], &speed, stats);
        mhd2_y_rate(s->rate + (n - 1) * n + x, s->y_incoming[x], wrap, (double)n);
        mhd2_y_rate(s->rate + x, wrap, s->y_first_face[x], (double)n);
    }
    stats->speeds[1] = speed;
}

static void mhd2_update(void *opaque, size_t worker)
{
    mhd2_sweep *s = opaque;
    const size_t cells = s->n * s->n;
    const size_t begin = cells * worker / s->workers;
    const size_t end = cells * (worker + 1) / s->workers;
    mhd2_stats *stats = &s->stats[worker];
    double min_density = INFINITY, min_pressure = INFINITY;
    ck_mhd2_status status = CK_MHD2_OK;
    for (size_t i = begin; i < end; ++i) {
        ck_mhd2_state next;
        for (size_t m = 0; m < CK_MHD2_COMPONENTS; ++m) {
            next.q[m] = s->state[i].q[m] + s->dt * s->rate[i].q[m];
        }
        mhd2_primitive v = mhd2_primitives(&next);
        const ck_mhd2_status euler = mhd2_classify(&next, v);
        if (euler > status) {
            status = euler;
        }
        min_density = fmin(min_density, next.q[CK_MHD2_RHO]);
        min_pressure = fmin(min_pressure, v.pressure);
        if (s->base != NULL) {
            for (size_t m = 0; m < CK_MHD2_COMPONENTS; ++m) {
                next.q[m] = 0.5 * s->base[i].q[m] + 0.5 * next.q[m];
            }
            v = mhd2_primitives(&next);
            const ck_mhd2_status combined = mhd2_classify(&next, v);
            if (combined > status) {
                status = combined;
            }
            min_density = fmin(min_density, next.q[CK_MHD2_RHO]);
            min_pressure = fmin(min_pressure, v.pressure);
        }
        s->output[i] = next;
    }
    stats->status = status;
    stats->min_density = min_density;
    stats->min_pressure = min_pressure;
}

static void mhd2_workers(mhd2_sweep *s, void (*run)(void *, size_t))
{
#if defined(__APPLE__)
    if (s->workers > 1) {
        dispatch_apply_f(s->workers, dispatch_get_global_queue(DISPATCH_QUEUE_PRIORITY_DEFAULT, 0),
                         s, run);
        return;
    }
#endif
    run(s, 0);
}

static ck_mhd2_status mhd2_rate(mhd2_sweep *s, const ck_mhd2_state *state, double *rate,
                                size_t *flattened)
{
    s->state = state;
    memset(s->stats, 0, s->workers * sizeof(*s->stats));
    mhd2_workers(s, mhd2_sweep_x);
    mhd2_workers(s, mhd2_sweep_y);
    double sx = 0.0, sy = 0.0;
    for (size_t w = 0; w < s->workers; ++w) {
        const mhd2_stats *stats = &s->stats[w];
        if (stats->status != CK_MHD2_OK) {
            return stats->status;
        }
        sx = fmax(sx, stats->speeds[0]);
        sy = fmax(sy, stats->speeds[1]);
        *flattened += stats->flattened;
    }
    *rate = (double)s->n * (sx + sy);
    return isfinite(*rate) ? CK_MHD2_OK : CK_MHD2_NONFINITE;
}

static ck_mhd2_status mhd2_stage(mhd2_sweep *s, const ck_mhd2_state *base, ck_mhd2_state *out,
                                 double dt, double minima[2])
{
    s->base = base;
    s->output = out;
    s->dt = dt;
    mhd2_workers(s, mhd2_update);
    ck_mhd2_status status = CK_MHD2_OK;
    for (size_t w = 0; w < s->workers; ++w) {
        const mhd2_stats *stats = &s->stats[w];
        if (stats->status > status) {
            status = stats->status;
        }
        minima[0] = fmin(minima[0], stats->min_density);
        minima[1] = fmin(minima[1], stats->min_pressure);
    }
    return status;
}

static double mhd2_seconds(void)
{
    struct timespec now;
    if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) {
        return NAN;
    }
    return (double)now.tv_sec + 1e-9 * (double)now.tv_nsec;
}

static ck_mhd2_status mhd2_advance(mhd2_sweep *s, ck_mhd2_state *state, ck_mhd2_state *middle,
                                   ck_mhd2_state *next, double end, ck_mhd2_state *output,
                                   ck_mhd2_report *report, ck_mhd2_observer observer, void *context)
{
    const size_t cells = s->n * s->n;
    const double started = mhd2_seconds();
    if (observer != NULL) {
        observer(0, 0.0, state, cells, context);
    }
    for (double time = 0.0; time < end;) {
        if (report->steps >= MHD2_MAX_STEPS || !(mhd2_seconds() - started <= 3600.0)) {
            return CK_MHD2_LIMIT;
        }
        const double remaining = end - time;
        double rate;
        ck_mhd2_status status = mhd2_rate(s, state, &rate, &report->flattened);
        if (status != CK_MHD2_OK) {
            return status;
        }
        double dt = fmin(remaining, 0.35 / rate);
        for (size_t retry = 0;; ++retry) {
            if (!(dt > 0.0 && time + dt > time)) {
                return CK_MHD2_STEP_FAILED;
            }
            double minima[2] = {report->min_density, report->min_pressure};
            double stage_rate = 0.0;
            status = mhd2_stage(s, NULL, middle, dt, minima);
            if (status == CK_MHD2_OK) {
                status = mhd2_rate(s, middle, &stage_rate, &report->flattened);
                if (status == CK_MHD2_OK) {
                    status = dt * stage_rate <= 0.45 ? mhd2_stage(s, state, next, dt, minima)
                                                    : CK_MHD2_INADMISSIBLE;
                }
            }
            if (status == CK_MHD2_OK) {
                report->max_stage_cfl = fmax(report->max_stage_cfl, dt * fmax(rate, stage_rate));
                report->min_density = minima[0];
                report->min_pressure = minima[1];
                ++report->steps;
                time = dt >= remaining ? end : time + dt;
                ck_mhd2_state *old = state;
                state = next;
                next = old;
                if (observer != NULL) {
                    observer(report->steps, time, state, cells, context);
                }
                break;
            }
            if (status != CK_MHD2_INADMISSIBLE) {
                return status;
            }
            if (retry == MHD2_MAX_RETRIES) {
                return CK_MHD2_STEP_FAILED;
            }
            ++report->retries;
            dt *= 0.5;
            status = mhd2_rate(s, state, &rate, &report->flattened);
            if (status != CK_MHD2_OK) {
                return status;
            }
        }
    }
    memcpy(output, state, cells * sizeof(*output));
    return CK_MHD2_OK;
}

ck_mhd2_status ck_mhd2_solve_observed(const ck_mhd2_config *config, const ck_mhd2_state *initial,
                                      ck_mhd2_state *output, ck_mhd2_report *report,
                                      ck_mhd2_observer observer, void *context)
{
    if (config == NULL || initial == NULL || output == NULL || report == NULL || config->n < 3 ||
        config->workers == 0 || config->workers > MHD2_MAX_WORKERS ||
        !isfinite(config->final_time) || config->final_time < 0.0 ||
        config->n > SIZE_MAX / (4 * sizeof(*output)) / config->n ||
        config->n > SIZE_MAX / (2 * sizeof(mhd2_face))) {
        return CK_MHD2_INVALID;
    }
    const size_t n = config->n, cells = n * n;
    ck_mhd2_report local = {.workers = 1, .min_density = INFINITY, .min_pressure = INFINITY};
    for (size_t i = 0; i < cells; ++i) {
        const mhd2_primitive v = mhd2_primitives(initial + i);
        const ck_mhd2_status status = mhd2_classify(initial + i, v);
        if (status != CK_MHD2_OK) {
            return status;
        }
        local.min_density = fmin(local.min_density, initial[i].q[CK_MHD2_RHO]);
        local.min_pressure = fmin(local.min_pressure, v.pressure);
    }
    ck_mhd2_state *fields = malloc(4 * cells * sizeof(*fields));
    ck_mhd2_state *faces = malloc(2 * n * sizeof(*faces));
    mhd2_face *traces = malloc(2 * n * sizeof(*traces));
    if (fields == NULL || faces == NULL || traces == NULL) {
        free(fields);
        free(faces);
        free(traces);
        return CK_MHD2_ALLOC;
    }
#if defined(__APPLE__)
    local.workers = config->workers;
#endif
    mhd2_sweep work = {.n = n, .workers = local.workers, .rate = fields + 3 * cells,
                       .y_first_face = faces, .y_incoming = faces + n,
                       .y_first_trace = traces, .y_previous = traces + n};
    memcpy(fields, initial, cells * sizeof(*fields));
    const ck_mhd2_status status = mhd2_advance(&work, fields, fields + cells, fields + 2 * cells,
                                              config->final_time, output, &local, observer, context);
    if (status == CK_MHD2_OK) {
        *report = local;
    }
    free(fields);
    free(faces);
    free(traces);
    return status;
}

ck_mhd2_status ck_mhd2_solve(const ck_mhd2_config *config, const ck_mhd2_state *initial,
                             ck_mhd2_state *output, ck_mhd2_report *report)
{
    return ck_mhd2_solve_observed(config, initial, output, report, NULL, NULL);
}
