#ifndef CK_DG2_INTERNAL_H
#define CK_DG2_INTERNAL_H

#include "dg2.h"

enum { CK_DG2_MODES = 9, CK_DG2_FACE_MODES = 3 };

typedef void (*ck_dg2_rhs)(size_t side, const double *state, double *slope,
                           double *flux_x, double *flux_y);

ck_dg2_status ck_dg2_integrate(const ck_dg2_config *config, const double *initial, double *output,
                               double *workspace, size_t workspace_values, ck_dg2_rhs rhs);

#endif
