#include "burgers2_internal.h"

typedef struct {
    size_t volume_calls, x_trace_calls, y_trace_calls, x_flux_calls, y_flux_calls;
} ck_burgers2_counts;

const ck_burgers2_components *ck_burgers2_time_components(int degree, int provider);

static _Thread_local const ck_burgers2_components *selected;
static _Thread_local ck_burgers2_counts active;

static void count_volume(const double *q, double *vx, double *vy)
{
    ++active.volume_calls;
    selected->volume(q, vx, vy);
}

static double count_trace(const double *q, int axis, int side, double tangent)
{
    if (axis == 0) {
        ++active.x_trace_calls;
    } else {
        ++active.y_trace_calls;
    }
    return selected->trace(q, axis, side, tangent);
}

static double count_flux(int axis, double left, double right)
{
    if (axis == 0) {
        ++active.x_flux_calls;
    } else {
        ++active.y_flux_calls;
    }
    return selected->face_flux(axis, left, right);
}

int ck_burgers2_count_dispatch(int provider, const ck_burgers2_config *config,
                               const double *initial, double *out, ck_burgers2_stats *stats,
                               ck_burgers2_counts *counts)
{
    static const ck_burgers2_components instrumented = {count_volume, count_trace, count_flux};
    active = (ck_burgers2_counts){0};
    selected = ck_burgers2_time_components(config->degree, provider);
    const ck_burgers2_status status = ck_burgers2_solve_with(*config, &instrumented, initial, out, stats);
    *counts = active;
    return status;
}
