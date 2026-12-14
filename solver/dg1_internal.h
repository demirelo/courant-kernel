#ifndef CK_DG1_INTERNAL_H
#define CK_DG1_INTERNAL_H

#include "dg1.h"

typedef void (*ck_dg1_rhs)(const ck_dg1_config *config, const double *state, double *rhs);

/* Share the validated Runge–Kutta driver with matched spatial-kernel comparisons. */
ck_dg1_status ck_dg1_integrate(const ck_dg1_config *config, const double *initial,
                               double *output, double *workspace, size_t workspace_values,
                               ck_dg1_rhs rhs);

#endif
