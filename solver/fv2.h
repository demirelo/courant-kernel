#ifndef CK_FV2_H
#define CK_FV2_H

#include <stddef.h>

typedef struct ck_fv2_plan ck_fv2_plan;

typedef enum {
    CK_FV2_OK = 0,
    CK_FV2_INVALID,
    CK_FV2_ALLOC,
    CK_FV2_NONFINITE
} ck_fv2_status;

typedef struct {
    size_t cells_per_axis;
    size_t step_multiple;
    double angular_velocity;
    double y_diffusivity;
    double final_time;
    double cfl;
} ck_fv2_config;

typedef struct {
    size_t steps;
    double dx;
    double dt;
} ck_fv2_info;

/* Second-order finite volumes on the periodic unit square. Select rigid
 * rotation (angular_velocity != 0, y_diffusivity == 0) or Y-only diffusion
 * (angular_velocity == 0, y_diffusivity >= 0). Positive angular velocity
 * gives counterclockwise rotation about (0.5, 0.5). Step counts round up
 * to step_multiple to permit evenly spaced output times. */
ck_fv2_status ck_fv2_plan_create(const ck_fv2_config *cfg, ck_fv2_plan **out);
ck_fv2_info ck_fv2_plan_info(const ck_fv2_plan *p);
void ck_fv2_plan_destroy(ck_fv2_plan *p);

/* Arrays contain n*n binary64 cell averages in row-major [y,x] order.
 * Input and output may alias. A plan permits one solve at a time. Errors
 * leave out unmodified. Advance accepts 0 through plan_info.steps steps. */
ck_fv2_status ck_fv2_solve(ck_fv2_plan *p, const double *input, double *out);
ck_fv2_status ck_fv2_advance(ck_fv2_plan *p, size_t steps, const double *input, double *out);

#endif
