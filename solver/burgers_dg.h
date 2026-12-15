#ifndef CK_BURGERS_DG_H
#define CK_BURGERS_DG_H

#include <stddef.h>

typedef struct { double mode[3]; } ck_burgers_dg_cell;

typedef struct {
    size_t cells;
    int degree, periodic, limited;
    double final_time;
} ck_burgers_dg_config;

typedef struct {
    size_t steps, retries, slope_changes, scalings, mean_violations;
    size_t initial_node_violations, initial_node_violations_over_tol;
    size_t node_violations, node_violations_over_tol;
    int failure_stage;
    double time, maximum_cfl, maximum_dt_over_dx, integrated_outflow;
    double initial_mass, final_mass, maximum_mass_balance_error, maximum_mean_violation;
    double initial_maximum_node_violation, maximum_node_violation;
} ck_burgers_dg_stats;

typedef enum {
    CK_BURGERS_DG_OK, CK_BURGERS_DG_INVALID, CK_BURGERS_DG_ALLOC, CK_BURGERS_DG_NONFINITE,
    CK_BURGERS_DG_RETRY_LIMIT, CK_BURGERS_DG_STEP_LIMIT
} ck_burgers_dg_status;

/* Uniform cells on [0,1]. Modes multiply the unnormalized Legendre basis.
 * For degree 1 the third mode is unused and the output sets it to zero.
 * The range limiter is for the open nonnegative pulse. Input may alias
 * output. A failed integration returns the last accepted field and time. */
ck_burgers_dg_status ck_burgers_dg_solve(ck_burgers_dg_config config,
                                       const ck_burgers_dg_cell *initial,
                                       ck_burgers_dg_cell *out, ck_burgers_dg_stats *stats);

#endif
