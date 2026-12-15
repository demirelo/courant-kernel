#ifndef CK_BURGERS_INTERNAL_H
#define CK_BURGERS_INTERNAL_H

#include "burgers.h"

typedef double (*burgers_euler)(ck_burgers_plan *, const double *, double *);

struct ck_burgers_plan {
    ck_burgers_info info;
    size_t n;
    int periodic;
    double speed_bound;
    double scale;
    double boundary_mass;
    burgers_euler euler;
    double *left;
    double *right;
    double *left_wave;
    double *right_wave;
    double *stage;
    double *work[2];
    double storage[];
};

ck_burgers_status burgers_create(const ck_burgers_config *cfg, ck_burgers_plan **out,
                                 burgers_euler euler);

#endif
