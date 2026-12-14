#ifndef CK_DG2_H
#define CK_DG2_H

#include <stddef.h>

typedef struct {
    size_t side;
    double dt;
    size_t steps;
} ck_dg2_config;

typedef enum {
    CK_DG2_OK = 0,
    CK_DG2_INVALID,
    CK_DG2_NONFINITE
} ck_dg2_status;

/* Return the number of doubles in the workspace. Zero signals an invalid grid. */
size_t ck_dg2_workspace_values(size_t side);

/*
 * Advance f_t + (0.5-y) f_x + (x-0.5) f_y = 0 with SSPRK(3,3) on the
 * periodic unit square. The grid side is even and dt*side is at most 1/8.
 * Fields have shape [y cell, x cell, y mode, x mode] with three unnormalized
 * Legendre modes in each dimension. Initial and output can alias, but the
 * caller's workspace is disjoint from both. Output is written on success only.
 */
ck_dg2_status ck_dg2_solve(const ck_dg2_config *config, const double *initial, double *output,
                           double *workspace, size_t workspace_values);

#endif
