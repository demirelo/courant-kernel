#ifndef CK_BURGERS2_INTERNAL_H
#define CK_BURGERS2_INTERNAL_H

#include "burgers2.h"

typedef struct {
    void (*volume)(const double *q, double *vx, double *vy);
    double (*trace)(const double *q, int axis, int side, double tangent);
    double (*face_flux)(int axis, double left, double right);
} ck_burgers2_components;

extern const ck_burgers2_components ck_burgers2_ops_generated_p1;
extern const ck_burgers2_components ck_burgers2_ops_generated_p2;
extern const ck_burgers2_components ck_burgers2_ops_gauss_p1;
extern const ck_burgers2_components ck_burgers2_ops_gauss_p2;

ck_burgers2_status ck_burgers2_solve_with(ck_burgers2_config config, const ck_burgers2_components *ops,
                                         const double *initial, double *out, ck_burgers2_stats *stats);

/* Compute a single unsplit residual on disjoint fields. This entry point
 * leaves out the time-stage bound so signed stencil probes can use any
 * finite modal vector. A null callback or invalid shape returns invalid. */
ck_burgers2_status ck_burgers2_rhs(ck_burgers2_config config, const ck_burgers2_components *ops,
                                   const double *q, double *rhs);

#endif
