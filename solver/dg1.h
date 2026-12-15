#ifndef CK_DG1_H
#define CK_DG1_H

#include <stddef.h>

typedef struct {
    size_t cells;
    unsigned degree;
    double cell_width;
    double speed;
    double dt;
    size_t steps;
} ck_dg1_config;

typedef enum {
    CK_DG1_OK = 0,
    CK_DG1_INVALID,
    CK_DG1_NONFINITE
} ck_dg1_status;

/* Return the workspace length in doubles. Zero signals an invalid grid or degree. */
size_t ck_dg1_workspace_values(size_t cells, unsigned degree);

/*
 * Advance constant-speed advection on a uniform periodic grid with SSPRK(3,3).
 * Each cell stores degree + 1 coefficients in the Legendre basis P_0, ..., P_p
 * on [-1,1]. Supports p = 1 or 2 and a Courant number of at most 1/8.
 * Initial and output can be the same array. Workspace must be disjoint from
 * them. The output is written only upon success. Steps may be zero.
 */
ck_dg1_status ck_dg1_solve(const ck_dg1_config *config, const double *initial,
                           double *output, double *workspace, size_t workspace_values);

#endif
