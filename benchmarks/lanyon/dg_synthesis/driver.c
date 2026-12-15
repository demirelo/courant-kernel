#include "burgers_dg_internal.h"
#include "burgers_volume_generated.h"

static ck_burgers_dg_cell synthesized_volume(int degree, ck_burgers_dg_cell q)
{
    ck_burgers_dg_cell v = {{0}};
    if (degree == 1) {
        ck_burgers_volume_p1(q.mode[0], q.mode[1], &v.mode[0], &v.mode[1]);
    } else {
        ck_burgers_volume_p2(q.mode[0], q.mode[1], q.mode[2], &v.mode[0], &v.mode[1], &v.mode[2]);
    }
    return v;
}

ck_burgers_dg_status ck_burgers_dg_synthesized_solve(ck_burgers_dg_config config,
                                                  const ck_burgers_dg_cell *initial,
                                                  ck_burgers_dg_cell *out, ck_burgers_dg_stats *stats)
{
    burgers_dg_components ops = burgers_dg_native;
    ops.volume = synthesized_volume;
    return burgers_dg_solve_with(config, &ops, initial, out, stats);
}

double ck_burgers_dg_synthesized_residual(ck_burgers_dg_config config, const ck_burgers_dg_cell *q,
                                        ck_burgers_dg_cell *rhs)
{
    burgers_dg_components ops = burgers_dg_native;
    ops.volume = synthesized_volume;
    return burgers_dg_residual(config, &ops, q, rhs);
}

double ck_burgers_dg_gauss_residual(ck_burgers_dg_config config, const ck_burgers_dg_cell *q,
                                   ck_burgers_dg_cell *rhs)
{
    return burgers_dg_residual(config, &burgers_dg_native, q, rhs);
}
