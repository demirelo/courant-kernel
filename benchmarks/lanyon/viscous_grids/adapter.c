#include "adapter.h"
#include "viscous_grids_generated.h"
#include "viscous_grids_internal.h"

#define DECLARE_PIN(dim)                                                                              \
    int ck_viscous_grids_##dim##d_valid_viscosity(double viscosity);                                    \
    void ck_viscous_grids_##dim##d_probe(                                                              \
        size_t n, double viscosity, size_t axis, const double *field, size_t i,                      \
        int guarded, ck_viscous_grids_probe_result *out);                                             \
    void ck_viscous_grids_##dim##d_raw_stage(                                                          \
        size_t n, double scale, double dx, double inverse_dx, double viscosity,                      \
        const double *input, double *output, double *left, double *right, double *minus,              \
        double *plus, double *diffusive);                                                            \
    void ck_viscous_grids_##dim##d_guarded_stage(                                                      \
        size_t n, double scale, double dx, double inverse_dx, double viscosity,                      \
        const double *input, double *output, double *left, double *right, double *minus,              \
        double *plus, double *diffusive)

DECLARE_PIN(2);
DECLARE_PIN(3);
#undef DECLARE_PIN

#define SOLVERS(mode)                                                                              \
    ck_viscous_grids_status ck_viscous_grids_public_##mode##_solve(                                  \
        const ck_viscous_grids_config *config, const double *initial, double *out,                   \
        ck_viscous_grids_stats *stats, ck_viscous_grids_observer observer, void *context)              \
    {                                                                                               \
        const int cube = config != NULL && config->d == 3;                                          \
        return ck_viscous_grids_run(config, initial, out, stats, observer, NULL, context,             \
            cube ? ck_viscous_grids_3d_##mode##_stage : ck_viscous_grids_2d_##mode##_stage,            \
            cube ? ck_viscous_grids_3d_valid_viscosity : ck_viscous_grids_2d_valid_viscosity);         \
    }                                                                                               \
    ck_viscous_grids_status ck_viscous_grids_public_##mode##_solve_observed(                          \
        const ck_viscous_grids_config *config, const double *initial, double *out,                   \
        ck_viscous_grids_stats *stats, ck_viscous_grids_stage_observer observer, void *context)        \
    {                                                                                               \
        const int cube = config != NULL && config->d == 3;                                          \
        return ck_viscous_grids_run(config, initial, out, stats, NULL, observer, context,             \
            cube ? ck_viscous_grids_3d_##mode##_stage : ck_viscous_grids_2d_##mode##_stage,            \
            cube ? ck_viscous_grids_3d_valid_viscosity : ck_viscous_grids_2d_valid_viscosity);         \
    }

SOLVERS(raw)
SOLVERS(guarded)
#undef SOLVERS

static int probe_valid(size_t d, size_t n, size_t axis, const double *field,
                       size_t i, const ck_viscous_grids_probe_result *out)
{
    return field != NULL && out != NULL && axis < d && i < ck_vg_cells(d, n);
}

static int public_probe(size_t d, size_t n, double viscosity, size_t axis, const double *field,
                        size_t i, int guarded, ck_viscous_grids_probe_result *out)
{
    if (!probe_valid(d, n, axis, field, i, out)) {
        return CK_VISCOUS_GRIDS_INVALID;
    }
    if (d == 3) {
        ck_viscous_grids_3d_probe(n, viscosity, axis, field, i, guarded, out);
    } else {
        ck_viscous_grids_2d_probe(n, viscosity, axis, field, i, guarded, out);
    }
    return CK_VISCOUS_GRIDS_OK;
}

int ck_viscous_grids_raw_probe(size_t d, size_t n, double viscosity, size_t axis,
                               const double *field, size_t i, ck_viscous_grids_probe_result *out)
{
    return public_probe(d, n, viscosity, axis, field, i, 0, out);
}

int ck_viscous_grids_guarded_probe(size_t d, size_t n, double viscosity, size_t axis,
                                   const double *field, size_t i, ck_viscous_grids_probe_result *out)
{
    return public_probe(d, n, viscosity, axis, field, i, 1, out);
}

int ck_viscous_grids_generated_probe(size_t d, size_t n, double viscosity, size_t axis,
                                     const double *field, size_t i, ck_viscous_grids_probe_result *out)
{
    if (!probe_valid(d, n, axis, field, i, out)) {
        return CK_VISCOUS_GRIDS_INVALID;
    }
    const size_t stride = ck_vg_stride(n, axis);
    const size_t previous = ck_vg_neighbor(i, n, stride, 0);
    const size_t j = ck_vg_neighbor(i, n, stride, 1);
    const size_t next = ck_vg_neighbor(j, n, stride, 1);
    const double dx = 1.0 / (double)n;
    const double inverse_dx = 1.0 / dx;
    out->parameter_valid = isfinite(viscosity) && viscosity > 0.0;
    ck_vg_generated_reconstruct(field[previous], field[i], field[j], &out->trace_left, &out->trace_right);
    double l, r;
    ck_vg_generated_reconstruct(field[i], field[j], field[next], &l, &r);
    ck_vg_generated_waves(out->trace_right, l, &out->minus, &out->plus);
    out->flux = ck_vg_generated_flux(field[i]);
    out->interface_state = 0.5 * (field[i] + field[j]);
    for (size_t k = 0; k < 3; ++k) {
        if (k == axis) {
            out->gradient[k] = (field[j] - field[i]) * inverse_dx;
        } else if (k < d) {
            const size_t tangential = ck_vg_stride(n, k);
            const double a = field[ck_vg_neighbor(i, n, tangential, 1)] -
                             field[ck_vg_neighbor(i, n, tangential, 0)];
            const double b = field[ck_vg_neighbor(j, n, tangential, 1)] -
                             field[ck_vg_neighbor(j, n, tangential, 0)];
            out->gradient[k] = 0.5 * (a / (2.0 * dx) + b / (2.0 * dx));
        } else {
            out->gradient[k] = 0.0;
        }
    }
    out->viscous_flux = ck_vg_generated_diffusion(viscosity, inverse_dx, field[i], field[j]);
    return CK_VISCOUS_GRIDS_OK;
}
