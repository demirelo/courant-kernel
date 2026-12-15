#ifndef CK_BURGERS_DG_INTERNAL_H
#define CK_BURGERS_DG_INTERNAL_H

#include "burgers_dg.h"

typedef struct {
    double (*trace)(int degree, ck_burgers_dg_cell cell, int side);
    double (*flux)(double left, double right);
    ck_burgers_dg_cell (*volume)(int degree, ck_burgers_dg_cell cell);
} burgers_dg_components;

extern const burgers_dg_components burgers_dg_native;

/* Return net outward flux in the unit domain. The caller supplies
 * disjoint n-cell input and residual buffers. */
double burgers_dg_residual(ck_burgers_dg_config config, const burgers_dg_components *components,
                           const ck_burgers_dg_cell *q, ck_burgers_dg_cell *rhs);

ck_burgers_dg_status burgers_dg_solve_with(ck_burgers_dg_config config,
                                         const burgers_dg_components *components,
                                         const ck_burgers_dg_cell *initial,
                                         ck_burgers_dg_cell *out, ck_burgers_dg_stats *stats);

#endif
