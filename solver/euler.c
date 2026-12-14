#include "euler.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(__APPLE__)
#include <dispatch/dispatch.h>
#endif

enum { RHO, MX, MY, ENERGY, VARS };
enum { MAX_WORKERS = 64, MAX_RETRIES = 20 };

typedef struct {
    ck_euler_state conserved, flux;
    double speed;
} face_state;

typedef struct {
    double speeds[2], boundary[2][VARS];
    double min_density, min_pressure;
    size_t flattened;
    bool bad;
} worker_stats;

typedef struct {
    size_t nx, ny, workers;
    const ck_euler_state *state, *base;
    ck_euler_state *rate, *output, *y_inc;
    face_state *y_upwind;
    double dt;
    worker_stats stats[MAX_WORKERS];
} sweep;

typedef struct {
    double speeds[2], boundary[VARS];
    size_t flattened;
} rate_stats;

static inline double pressure(const ck_euler_state *s)
{
    const double mag2 = s->q[MX] * s->q[MX] + s->q[MY] * s->q[MY];
    return (1.4 - 1.0) * (s->q[ENERGY] - (0.5 * mag2) / s->q[RHO]);
}

static inline bool valid(const ck_euler_state *s, double p)
{
    return s->q[RHO] > 0.0 && isfinite(s->q[RHO]) && p > 0.0 && isfinite(p);
}

#if defined(CK_EULER_PINNED_COMPONENTS)
#include "euler_pinned.inc"
#else
static inline face_state physical(ck_euler_state s, bool y_axis, double p)
{
    const size_t normal = y_axis ? MY : MX;
    const double velocity = s.q[normal] / s.q[RHO];
    const double sound = sqrt(1.4 * p / s.q[RHO]);
    face_state result = {s, {{s.q[normal], velocity * s.q[MX], velocity * s.q[MY],
                              velocity * (s.q[ENERGY] + p)}}, fabs(velocity) + sound};
    result.flux.q[normal] += p;
    return result;
}

static inline double minmod(double lo, double hi)
{
    if (lo > 0.0 && hi > 0.0) {
        return lo < hi ? lo : hi;
    }
    if (lo < 0.0 && hi < 0.0) {
        return lo > hi ? lo : hi;
    }
    return 0.0;
}

static inline void raw_traces(const ck_euler_state *left, const ck_euler_state *center,
                               const ck_euler_state *right, bool y_axis,
                               ck_euler_state *lo, ck_euler_state *hi)
{
    (void)y_axis;
    for (size_t m = 0; m < VARS; ++m) {
        const double value = center->q[m];
        const double half_slope = 0.5 * minmod(value - left->q[m], right->q[m] - value);
        lo->q[m] = value - half_slope;
        hi->q[m] = value + half_slope;
    }
}
#endif

static inline void traces(const ck_euler_state *left, const ck_euler_state *center,
                           const ck_euler_state *right, bool y_axis, face_state *minus,
                           face_state *plus, size_t *flattened)
{
    ck_euler_state lo, hi;
    raw_traces(left, center, right, y_axis, &lo, &hi);
    double pl = pressure(&lo), ph = pressure(&hi);
    if (!valid(&lo, pl) || !valid(&hi, ph)) {
        lo = hi = *center;
        pl = ph = pressure(center);
        ++*flattened;
    }
    *minus = physical(lo, y_axis, pl);
    *plus = physical(hi, y_axis, ph);
}

static inline ck_euler_state lax_face(face_state left, face_state right, double *max_speed)
{
    const double speed = fmax(left.speed, right.speed);
    if (speed > *max_speed) {
        *max_speed = speed;
    }
    ck_euler_state result;
    for (size_t m = 0; m < VARS; ++m) {
        const double jump = right.conserved.q[m] - left.conserved.q[m];
        /* F_left + A^- = F_right - A^+. With the within-cell flux
           difference this gives a conservative difference of face fluxes. */
        result.q[m] = 0.5 * (left.flux.q[m] + right.flux.q[m] - speed * jump);
    }
    return result;
}

static void sweep_x(void *opaque, size_t worker)
{
    sweep *s = opaque;
    const size_t begin = s->ny * worker / s->workers;
    const size_t end = s->ny * (worker + 1) / s->workers;
    worker_stats *stats = &s->stats[worker];
    double speed = 0.0;
    size_t flattened = 0;
    for (size_t y = begin; y < end; ++y) {
        const ck_euler_state *row = s->state + y * s->nx;
        ck_euler_state *rate = s->rate + y * s->nx;
        face_state prev = physical(row[0], false, pressure(&row[0]));
        ck_euler_state inc = prev.flux;
        const ck_euler_state boundary = inc;
        speed = fmax(speed, prev.speed);
        for (size_t x = 1; x < s->nx; ++x) {
            face_state minus, plus;
            const size_t right = x + 1 < s->nx ? x + 1 : x;
            traces(row + x - 1, row + x, row + right, false, &minus, &plus, &flattened);
            const ck_euler_state face = lax_face(prev, minus, &speed);
            for (size_t m = 0; m < VARS; ++m) {
                rate[x - 1].q[m] = (double)s->nx * (inc.q[m] - face.q[m]);
            }
            inc = face;
            prev = plus;
        }
        speed = fmax(speed, prev.speed);
        for (size_t m = 0; m < VARS; ++m) {
            rate[s->nx - 1].q[m] = (double)s->nx * (inc.q[m] - prev.flux.q[m]);
            stats->boundary[0][m] += boundary.q[m] - prev.flux.q[m];
        }
    }
    stats->speeds[0] = speed;
    stats->flattened = flattened;
}

static void sweep_y(void *opaque, size_t worker)
{
    sweep *s = opaque;
    const size_t begin = s->nx * worker / s->workers;
    const size_t end = s->nx * (worker + 1) / s->workers;
    worker_stats *stats = &s->stats[worker];
    double speed = 0.0;
    size_t flattened = 0;
    for (size_t x = begin; x < end; ++x) {
        const face_state bottom = physical(s->state[x], true, pressure(&s->state[x]));
        s->y_upwind[x] = bottom;
        s->y_inc[x] = bottom.flux;
        speed = fmax(speed, bottom.speed);
        for (size_t m = 0; m < VARS; ++m) {
            stats->boundary[1][m] += bottom.flux.q[m];
        }
    }
    for (size_t y = 1; y < s->ny; ++y) {
        const ck_euler_state *row = s->state + y * s->nx;
        const size_t right = y + 1 < s->ny ? s->nx : 0;
        ck_euler_state *rate = s->rate + (y - 1) * s->nx;
        for (size_t x = begin; x < end; ++x) {
            face_state minus, plus;
            traces(row - s->nx + x, row + x, row + right + x, true, &minus, &plus, &flattened);
            const ck_euler_state face = lax_face(s->y_upwind[x], minus, &speed);
            for (size_t m = 0; m < VARS; ++m) {
                rate[x].q[m] += (double)s->ny * (s->y_inc[x].q[m] - face.q[m]);
            }
            s->y_inc[x] = face;
            s->y_upwind[x] = plus;
        }
    }
    ck_euler_state *rate = s->rate + (s->ny - 1) * s->nx;
    for (size_t x = begin; x < end; ++x) {
        const face_state top = s->y_upwind[x];
        speed = fmax(speed, top.speed);
        for (size_t m = 0; m < VARS; ++m) {
            rate[x].q[m] += (double)s->ny * (s->y_inc[x].q[m] - top.flux.q[m]);
            stats->boundary[1][m] -= top.flux.q[m];
        }
    }
    stats->speeds[1] = speed;
    stats->flattened += flattened;
}

static void update(void *opaque, size_t worker)
{
    sweep *s = opaque;
    const size_t count = s->nx * s->ny;
    const size_t begin = count * worker / s->workers;
    const size_t end = count * (worker + 1) / s->workers;
    worker_stats *stats = &s->stats[worker];
    double min_density = INFINITY, min_pressure = INFINITY;
    bool bad = false;
    for (size_t i = begin; i < end; ++i) {
        ck_euler_state next;
        for (size_t m = 0; m < VARS; ++m) {
            next.q[m] = s->state[i].q[m] + s->dt * s->rate[i].q[m];
        }
        double p = pressure(&next);
        bad |= !valid(&next, p);
        min_density = fmin(min_density, next.q[RHO]);
        min_pressure = fmin(min_pressure, p);
        if (s->base) {
            for (size_t m = 0; m < VARS; ++m) {
                next.q[m] = 0.5 * s->base[i].q[m] + 0.5 * next.q[m];
            }
            p = pressure(&next);
            bad |= !valid(&next, p);
            min_density = fmin(min_density, next.q[RHO]);
            min_pressure = fmin(min_pressure, p);
        }
        s->output[i] = next;
    }
    stats->bad = bad;
    stats->min_density = min_density;
    stats->min_pressure = min_pressure;
}

static void run_workers(sweep *s, void (*run)(void *, size_t))
{
#if defined(__APPLE__)
    if (s->workers > 1) {
        dispatch_apply_f(s->workers, dispatch_get_global_queue(DISPATCH_QUEUE_PRIORITY_DEFAULT, 0), s, run);
        return;
    }
#endif
    run(s, 0);
}

static rate_stats compute_rate(sweep *s, const ck_euler_state *state)
{
    s->state = state;
    memset(s->stats, 0, s->workers * sizeof(*s->stats));
    run_workers(s, sweep_x);
    run_workers(s, sweep_y);
    rate_stats result = {{0}, {0}, 0};
    for (size_t w = 0; w < s->workers; ++w) {
        const worker_stats *stats = &s->stats[w];
        result.speeds[0] = fmax(result.speeds[0], stats->speeds[0]);
        result.speeds[1] = fmax(result.speeds[1], stats->speeds[1]);
        result.flattened += stats->flattened;
        for (size_t m = 0; m < VARS; ++m) {
            result.boundary[m] += stats->boundary[0][m] / (double)s->ny +
                                  stats->boundary[1][m] / (double)s->nx;
        }
    }
    return result;
}

static bool update_stage(sweep *s, const ck_euler_state *base, ck_euler_state *output,
                          double dt, double minima[2])
{
    s->base = base;
    s->output = output;
    s->dt = dt;
    run_workers(s, update);
    for (size_t w = 0; w < s->workers; ++w) {
        if (s->stats[w].bad) {
            return false;
        }
        minima[0] = fmin(minima[0], s->stats[w].min_density);
        minima[1] = fmin(minima[1], s->stats[w].min_pressure);
    }
    return true;
}

static double courant_rate(const sweep *s, rate_stats rate)
{
    return (double)s->nx * rate.speeds[0] + (double)s->ny * rate.speeds[1];
}

static ck_euler_status advance(sweep *s, ck_euler_state *state, ck_euler_state *middle,
                                ck_euler_state *next, double end, ck_euler_state *output,
                                ck_euler_report *report)
{
    for (double time = 0.0; time < end;) {
        rate_stats first = compute_rate(s, state);
        const double rate = courant_rate(s, first);
        double dt = fmin(end - time, 0.40 / rate);
        bool accepted = false;
        for (size_t retry = 0; retry < MAX_RETRIES; ++retry) {
            if (!(dt > 0.0 && time + dt > time)) {
                return CK_EULER_STEP_FAILED;
            }
            double minima[2] = {report->min_density, report->min_pressure};
            if (update_stage(s, NULL, middle, dt, minima)) {
                const rate_stats second = compute_rate(s, middle);
                const double cfl = dt * courant_rate(s, second);
                if (cfl <= 0.45 && update_stage(s, state, next, dt, minima)) {
                    for (size_t m = 0; m < VARS; ++m) {
                        report->boundary_change[m] += 0.5 * dt * (first.boundary[m] + second.boundary[m]);
                    }
                    report->max_stage_cfl = fmax(report->max_stage_cfl, fmax(rate * dt, cfl));
                    report->flattened += first.flattened + second.flattened;
                    report->min_density = minima[0];
                    report->min_pressure = minima[1];
                    ++report->steps;
                    time += dt;
                    ck_euler_state *old = state;
                    state = next;
                    next = old;
                    accepted = true;
                    break;
                }
            }
            ++report->retries;
            dt *= 0.5;
            first = compute_rate(s, state);
        }
        if (!accepted) {
            return CK_EULER_STEP_FAILED;
        }
    }
    memcpy(output, state, s->nx * s->ny * sizeof(*output));
    return CK_EULER_OK;
}

ck_euler_status ck_euler_solve(const ck_euler_config *config, const ck_euler_state *initial,
                               ck_euler_state *output, ck_euler_report *report)
{
    if (!config || !initial || !output || !report || config->nx == 0 || config->ny == 0 ||
        config->workers == 0 || config->workers > MAX_WORKERS || !isfinite(config->final_time) ||
        config->final_time < 0.0 || config->nx > SIZE_MAX / sizeof(*output) / 4 / config->ny ||
        config->nx > SIZE_MAX / sizeof(face_state)) {
        return CK_EULER_INVALID;
    }
    const size_t count = config->nx * config->ny;
    ck_euler_report local = {0};
    local.min_density = local.min_pressure = INFINITY;
    local.workers = 1;
    for (size_t i = 0; i < count; ++i) {
        const double p = pressure(initial + i);
        if (!valid(initial + i, p)) {
            return CK_EULER_INADMISSIBLE;
        }
        local.min_density = fmin(local.min_density, initial[i].q[RHO]);
        local.min_pressure = fmin(local.min_pressure, p);
    }
    ck_euler_state *fields = malloc(4 * count * sizeof(*fields));
    ck_euler_state *y_inc = malloc(config->nx * sizeof(*y_inc));
    face_state *y_upwind = malloc(config->nx * sizeof(*y_upwind));
    if (!fields || !y_inc || !y_upwind) {
        free(fields);
        free(y_inc);
        free(y_upwind);
        return CK_EULER_ALLOC;
    }
#if defined(__APPLE__)
    local.workers = config->workers;
#endif
    sweep work = {.nx = config->nx, .ny = config->ny, .workers = local.workers,
                  .rate = fields + 3 * count, .y_inc = y_inc, .y_upwind = y_upwind};
    memcpy(fields, initial, count * sizeof(*fields));
    const ck_euler_status status = advance(&work, fields, fields + count, fields + 2 * count,
                                           config->final_time, output, &local);
    if (status == CK_EULER_OK) {
        *report = local;
    }
    free(fields);
    free(y_inc);
    free(y_upwind);
    return status;
}
