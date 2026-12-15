#ifndef CK_FV1_INTERNAL_H
#define CK_FV1_INTERNAL_H

#include "fv1.h"

typedef void (*fv1_euler_fn)(ck_fv1_plan *, const double *, double *);

struct ck_fv1_plan {
    ck_fv1_info info;
    size_t cells;
    double velocity;
    double diffusivity;
    double positive_speed;
    double negative_speed;
    double scale;
    fv1_euler_fn euler;
    double *left;
    double *right;
    double *left_wave;
    double *right_wave;
    double *diffusion_flux;
    double *stage;
    double *work[2];
    double storage[];
};

/* Benchmark injection point. Both implementations use the same plan,
 * time integration, input/output checks and workspace layout. */
ck_fv1_status fv1_create(const ck_fv1_config *config, ck_fv1_plan **out,
                         fv1_euler_fn euler);

#endif
