#ifndef CK_DG_STEPS_DRIVER_H
#define CK_DG_STEPS_DRIVER_H

#include "burgers_dg_internal.h"

enum { CK_STEPS_CONTROL, CK_STEPS_SMALLER };
enum { CK_STEPS_NATIVE, CK_STEPS_PUBLIC, CK_STEPS_SYNTHESIZED };

typedef ck_burgers_dg_status (*ck_dg_steps_solver)(int rule, int provider,
    ck_burgers_dg_config config, const ck_burgers_dg_cell *initial,
    ck_burgers_dg_cell *out, ck_burgers_dg_stats *stats);

ck_burgers_dg_status ck_dg_steps_solve(int rule, int provider, ck_burgers_dg_config config,
                                     const ck_burgers_dg_cell *initial,
                                     ck_burgers_dg_cell *out, ck_burgers_dg_stats *stats);

#endif
