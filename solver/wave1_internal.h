#ifndef CK_WAVE1_INTERNAL_H
#define CK_WAVE1_INTERNAL_H

#include "wave1.h"

typedef void (*wave1_update)(ck_wave1_plan *, const double *, double *);

struct ck_wave1_plan {
    ck_wave1_info info;
    size_t n;
    double velocity;
    double positive_speed;
    double negative_speed;
    double scale;
    double predictor;
    wave1_update update;
    double *left;
    double *right;
    double *left_wave;
    double *right_wave;
    double *work[2];
    double storage[];
};

ck_wave1_status wave1_create(const ck_wave1_config *cfg, ck_wave1_plan **out, wave1_update update);

#endif
