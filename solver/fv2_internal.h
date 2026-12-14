#ifndef CK_FV2_INTERNAL_H
#define CK_FV2_INTERNAL_H

#include "fv2.h"

typedef void (*fv2_euler)(ck_fv2_plan *, const double *, double *);

struct ck_fv2_plan {
    ck_fv2_info info;
    size_t n;
    size_t cells;
    double diffusivity;
    double scale;
    double *speeds;
    double *x_flux;
    double *y_flux;
    double *stage;
    double *work[2];
    fv2_euler euler;
    double storage[];
};

/* The benchmark installs the spatial stage built from Lanyon components. */
ck_fv2_status fv2_create(const ck_fv2_config *cfg, ck_fv2_plan **out, fv2_euler euler);

#endif
