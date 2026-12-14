#ifndef CK_WAVE1_H
#define CK_WAVE1_H

#include <stddef.h>

typedef struct ck_wave1_plan ck_wave1_plan;

typedef enum {
    CK_WAVE1_OK = 0,
    CK_WAVE1_INVALID,
    CK_WAVE1_ALLOC,
    CK_WAVE1_NONFINITE
} ck_wave1_status;

typedef struct {
    size_t cells;
    double length;
    double velocity;
    double final_time;
    double cfl;
} ck_wave1_config;

typedef struct {
    size_t steps;
    double dx;
    double dt;
} ck_wave1_info;

/* Pure scalar advection on a periodic line, with constant speed and
 * 0 < cfl <= 1. Each fully discrete step uses minmod, a half-step predictor
 * and both signed fluctuations. Arrays hold config.cells binary64 values.
 * Input and output may alias. Errors leave output intact. */
ck_wave1_status ck_wave1_plan_create(const ck_wave1_config *cfg, ck_wave1_plan **out);
ck_wave1_info ck_wave1_plan_info(const ck_wave1_plan *p);
void ck_wave1_plan_destroy(ck_wave1_plan *p);
ck_wave1_status ck_wave1_solve(ck_wave1_plan *p, const double *initial, double *out);
ck_wave1_status ck_wave1_step(ck_wave1_plan *p, const double *initial, double *out);

#endif
