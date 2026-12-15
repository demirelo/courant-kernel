#include "vlasov.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

enum { MAX_STEPS = 200000 };

struct ck_vlasov_plan {
    unsigned nx, axes;
    int periodic_space;
    size_t count, velocity_cells;
    size_t cells[CK_VLASOV_MAX_AXES], stride[CK_VLASOV_MAX_AXES];
    double lower[CK_VLASOV_MAX_AXES], h[CK_VLASOV_MAX_AXES];
    double volume, cfl_rate;
    double *acceleration, *stage, *work[2];
    double storage[];
};

typedef struct { double value, correction; } sum;

static inline void add(sum *s, double x)
{
    const double y = x - s->correction;
    const double updated = s->value + y;
    s->correction = (updated - s->value) - y;
    s->value = updated;
}

static double center(const ck_vlasov_plan *p, unsigned axis, size_t i)
{
    return p->lower[axis] + ((double)i + 0.5) * p->h[axis];
}

static inline double speed(const ck_vlasov_plan *p, unsigned axis, size_t cell)
{
    if (axis < p->nx) {
        const unsigned vaxis = p->nx + axis;
        return center(p, vaxis, (cell / p->stride[vaxis]) % p->cells[vaxis]);
    }
    const size_t spatial_cell = cell / p->velocity_cells;
    return p->acceleration[spatial_cell * (p->axes - p->nx) + axis - p->nx];
}

ck_vlasov_status ck_vlasov_plan_create(const ck_vlasov_config *cfg, const double *field,
                                      ck_vlasov_plan **out)
{
    if (!out) {
        return CK_VLASOV_INVALID;
    }
    *out = NULL;
    if (!cfg || !field || cfg->spatial_dims < 1 || cfg->velocity_dims > 3 ||
        cfg->spatial_dims > cfg->velocity_dims || (cfg->periodic_space != 0 && cfg->periodic_space != 1) ||
        !isfinite(cfg->charge) || !isfinite(cfg->particle_mass) || cfg->particle_mass <= 0.0) {
        return CK_VLASOV_INVALID;
    }

    ck_vlasov_plan grid = {.nx = cfg->spatial_dims, .axes = cfg->spatial_dims + cfg->velocity_dims,
                            .periodic_space = cfg->periodic_space, .volume = 1.0};
    size_t count = 1;
    for (unsigned j = grid.axes; j-- > 0;) {
        const size_t n = cfg->cells[j];
        if (n < 2 || n > SIZE_MAX / count || !isfinite(cfg->lower[j]) || !isfinite(cfg->upper[j])) {
            return CK_VLASOV_INVALID;
        }
        grid.lower[j] = cfg->lower[j];
        const double h = (cfg->upper[j] - cfg->lower[j]) / (double)n;
        if (!(h > 0.0) || !isfinite(h) || !isfinite(1.0 / h)) {
            return CK_VLASOV_INVALID;
        }
        grid.h[j] = h;
        grid.volume *= h;
        grid.cells[j] = n;
        grid.stride[j] = count;
        count *= n;
    }
    grid.count = count;
    grid.velocity_cells = grid.stride[grid.nx - 1];
    const size_t nx_cells = count / grid.velocity_cells;
    const size_t field_count = nx_cells * cfg->velocity_dims;
    if (!(grid.volume > 0.0) || !isfinite(grid.volume) ||
        count > (SIZE_MAX - sizeof(grid)) / (4 * sizeof(double))) {
        return CK_VLASOV_INVALID;
    }

    const double q_over_m = cfg->charge / cfg->particle_mass;
    if (!isfinite(q_over_m)) {
        return CK_VLASOV_INVALID;
    }
    ck_vlasov_plan *p = malloc(sizeof(*p) + (3 * count + field_count) * sizeof(double));
    if (!p) {
        return CK_VLASOV_ALLOC;
    }
    *p = grid;
    p->acceleration = p->storage;
    p->stage = p->acceleration + field_count;
    p->work[0] = p->stage + count;
    p->work[1] = p->work[0] + count;

    double max_a[3] = {0.0};
    for (size_t k = 0; k < field_count; ++k) {
        const double a = q_over_m * field[k];
        if (!isfinite(a)) {
            free(p);
            return CK_VLASOV_INVALID;
        }
        p->acceleration[k] = a;
        const size_t j = k % cfg->velocity_dims;
        max_a[j] = fmax(max_a[j], fabs(a));
    }
    for (unsigned j = 0; j < grid.nx; ++j) {
        const unsigned v = j + grid.nx;
        p->cfl_rate += fmax(fabs(center(p, v, 0)), fabs(center(p, v, p->cells[v] - 1))) / p->h[j];
    }
    for (unsigned j = 0; j < cfg->velocity_dims; ++j) {
        p->cfl_rate += max_a[j] / p->h[grid.nx + j];
    }
    if (!isfinite(p->cfl_rate)) {
        free(p);
        return CK_VLASOV_INVALID;
    }
    *out = p;
    return CK_VLASOV_OK;
}

void ck_vlasov_plan_destroy(ck_vlasov_plan *p)
{
    free(p);
}

static ck_vlasov_status measure(const ck_vlasov_plan *p, const double *field,
                                double *min_state, double *mass)
{
    double minimum = *min_state;
    sum total = {0};
    for (size_t i = 0; i < p->count; ++i) {
        const double value = field[i];
        if (!isfinite(value) || value < 0.0) {
            return CK_VLASOV_NONPHYSICAL;
        }
        minimum = fmin(minimum, value);
        if (mass) {
            add(&total, p->volume * value);
        }
    }
    *min_state = minimum;
    if (mass) {
        *mass = total.value;
        if (!isfinite(*mass)) {
            return CK_VLASOV_NONPHYSICAL;
        }
    }
    return CK_VLASOV_OK;
}

static inline double minmod(double a, double b)
{
    if (a > 0.0 && b > 0.0) {
        return fmin(a, b);
    }
    if (a < 0.0 && b < 0.0) {
        return fmax(a, b);
    }
    return 0.0;
}

static void euler(const ck_vlasov_plan *p, const double *f, double dt, double *next,
                  double outward[CK_VLASOV_MAX_AXES])
{
    memcpy(next, f, p->count * sizeof(double));
    for (unsigned j = 0; j < p->axes; ++j) {
        const size_t stride = p->stride[j], cells = p->cells[j];
        const size_t wrap = (cells - 1) * stride;
        const int periodic = j < p->nx && p->periodic_space;
        sum lost = {0};
        /* The speed is constant on each line parallel to this axis. Each
         * donor therefore supplies one interface flux, including at outflow. */
        for (size_t i = 0; i < p->count; ++i) {
            const double s = speed(p, j, i);
            if (s == 0.0 || f[i] == 0.0) {
                continue;
            }
            const size_t index = (i / stride) % cells;
            const size_t lo = index ? i - stride : periodic ? i + wrap : p->count;
            const size_t hi = index + 1 < cells ? i + stride : periodic ? i - wrap : p->count;
            const size_t up = s > 0 ? lo : hi, down = s > 0 ? hi : lo;
            const double west = up < p->count ? f[up] : 0.0;
            const double east = down < p->count ? f[down] : 0.0;
            const double trace = f[i] + 0.5 * minmod(f[i] - west, east - f[i]);
            const double transfer = ((dt * fabs(s)) / p->h[j]) * trace;
            next[i] -= transfer;
            if (down < p->count) {
                next[down] += transfer;
            } else {
                add(&lost, p->volume * transfer);
            }
        }
        outward[j] = lost.value;
    }
}

ck_vlasov_status ck_vlasov_euler(ck_vlasov_plan *p, const double *input, double dt, double *output,
                                 double outward[CK_VLASOV_MAX_AXES])
{
    if (!p || !input || !output || !outward || !isfinite(dt) || !(dt > 0.0)) {
        return CK_VLASOV_INVALID;
    }
    if (dt * p->cfl_rate > 0.5) {
        return CK_VLASOV_CFL;
    }
    double minimum = INFINITY;
    ck_vlasov_status rc = measure(p, input, &minimum, NULL);
    double lost[CK_VLASOV_MAX_AXES] = {0};
    if (rc == CK_VLASOV_OK) {
        euler(p, input, dt, p->stage, lost);
        rc = measure(p, p->stage, &minimum, NULL);
    }
    if (rc == CK_VLASOV_OK) {
        memcpy(output, p->stage, p->count * sizeof(double));
        memcpy(outward, lost, sizeof(lost));
    }
    return rc;
}

ck_vlasov_status ck_vlasov_solve(ck_vlasov_plan *p, const double *input, double final_time,
                                double *output, ck_vlasov_report *report)
{
    if (!p || !input || !output || !report || !isfinite(final_time) || final_time < 0.0) {
        return CK_VLASOV_INVALID;
    }
    *report = (ck_vlasov_report){.min_state = INFINITY};
    ck_vlasov_status rc = measure(p, input, &report->min_state, &report->initial_mass);
    if (rc != CK_VLASOV_OK) {
        return rc;
    }
    const double *f = input;
    sum lost[CK_VLASOV_MAX_AXES] = {{0}};
    double dt_limit = p->cfl_rate > 0.0 ? 0.5 / p->cfl_rate : INFINITY;
    if (isfinite(dt_limit) && dt_limit * p->cfl_rate > 0.5) {
        dt_limit = nextafter(dt_limit, 0.0);
    }
    while (report->reached_time < final_time) {
        const double remaining = final_time - report->reached_time;
        const double dt = fmin(dt_limit, remaining);
        if (report->steps == MAX_STEPS || report->reached_time + dt == report->reached_time) {
            return CK_VLASOV_LIMIT;
        }
        double first_loss[CK_VLASOV_MAX_AXES], second_loss[CK_VLASOV_MAX_AXES];
        double *next = p->work[report->steps % 2];
        euler(p, f, dt, p->stage, first_loss);
        rc = measure(p, p->stage, &report->min_state, NULL);
        if (rc != CK_VLASOV_OK) {
            return rc;
        }
        euler(p, p->stage, dt, next, second_loss);
        rc = measure(p, next, &report->min_state, NULL);
        if (rc != CK_VLASOV_OK) {
            return rc;
        }
        for (size_t i = 0; i < p->count; ++i) {
            next[i] = 0.5 * f[i] + 0.5 * next[i];
        }
        for (unsigned j = 0; j < p->axes; ++j) {
            add(&lost[j], 0.5 * first_loss[j] + 0.5 * second_loss[j]);
            report->outward[j] = lost[j].value;
        }
        f = next;
        ++report->steps;
        report->max_cfl = fmax(report->max_cfl, dt * p->cfl_rate);
        report->reached_time = dt == remaining ? final_time : report->reached_time + dt;
    }
    rc = measure(p, f, &report->min_state, &report->final_mass);
    if (rc == CK_VLASOV_OK) {
        memmove(output, f, p->count * sizeof(double));
    }
    return rc;
}
