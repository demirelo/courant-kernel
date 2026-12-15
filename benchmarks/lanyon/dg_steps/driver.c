#include "driver.h"
#include "../dg_synthesis/driver.c"

const burgers_dg_components *ck_dg_steps_public1(void);
const burgers_dg_components *ck_dg_steps_public2(void);

ck_burgers_dg_status ck_dg_steps_smaller_solve_with(ck_burgers_dg_config config,
    const burgers_dg_components *ops, const ck_burgers_dg_cell *initial,
    ck_burgers_dg_cell *out, ck_burgers_dg_stats *stats);

#ifdef CK_DG_STEPS_COUNTED
void ck_dg_steps_reset_counts(void);
void ck_dg_steps_smaller_reset_counts(void);
void ck_dg_steps_read_counts(size_t *attempts, size_t *rhs);
void ck_dg_steps_smaller_read_counts(size_t *attempts, size_t *rhs);

void ck_dg_steps_counts(int rule, size_t *attempts, size_t *rhs)
{
    if (rule == CK_STEPS_CONTROL) {
        ck_dg_steps_read_counts(attempts, rhs);
    } else {
        ck_dg_steps_smaller_read_counts(attempts, rhs);
    }
}
#endif

static burgers_dg_components operations(int provider, int degree)
{
    burgers_dg_components ops = burgers_dg_native;
    if (provider == CK_STEPS_PUBLIC) {
        ops = *(degree == 1 ? ck_dg_steps_public1() : ck_dg_steps_public2());
    } else if (provider == CK_STEPS_SYNTHESIZED) {
        ops.volume = synthesized_volume;
    }
    return ops;
}

ck_burgers_dg_status ck_dg_steps_solve(int rule, int provider, ck_burgers_dg_config config,
                                     const ck_burgers_dg_cell *initial,
                                     ck_burgers_dg_cell *out, ck_burgers_dg_stats *stats)
{
    const burgers_dg_components ops = operations(provider, config.degree);
    if (rule == CK_STEPS_CONTROL) {
#ifdef CK_DG_STEPS_COUNTED
        ck_dg_steps_reset_counts();
#endif
        return burgers_dg_solve_with(config, &ops, initial, out, stats);
    }
#ifdef CK_DG_STEPS_COUNTED
    ck_dg_steps_smaller_reset_counts();
#endif
    return ck_dg_steps_smaller_solve_with(config, &ops, initial, out, stats);
}

double ck_dg_steps_residual(int provider, ck_burgers_dg_config config,
                            const ck_burgers_dg_cell *q, ck_burgers_dg_cell *rhs)
{
    const burgers_dg_components ops = operations(provider, config.degree);
    return burgers_dg_residual(config, &ops, q, rhs);
}
