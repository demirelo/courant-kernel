#ifndef CK_FV1_H
#define CK_FV1_H

#include <stddef.h>

typedef struct ck_fv1_plan ck_fv1_plan;

typedef enum {
    CK_FV1_OK = 0,
    CK_FV1_INVALID,
    CK_FV1_ALLOC,
    CK_FV1_NONFINITE
} ck_fv1_status;

typedef struct {
    size_t cells;
    double length;
    double velocity;
    double diffusivity;
    double final_time;
    double cfl;
} ck_fv1_config;

typedef struct {
    size_t steps;
    double dx;
    double dt;
} ck_fv1_info;

/* Create a binary64 minmod finite-volume plan on a uniform periodic grid.
 * Use SSPRK2 with equally spaced steps and 0 < cfl <= 1, relative to
 * the rate 1.5*abs(velocity)/dx + 2*diffusivity/dx^2. */
ck_fv1_status ck_fv1_plan_create(const ck_fv1_config *config, ck_fv1_plan **out);
ck_fv1_info ck_fv1_plan_info(const ck_fv1_plan *plan);
void ck_fv1_plan_destroy(ck_fv1_plan *plan);

/* Both arrays have config.cells entries. The plan owns its workspace and
 * supports one call at a time. The arrays may alias. Errors leave out intact. */
ck_fv1_status ck_fv1_solve(ck_fv1_plan *plan, const double *initial, double *out);

/* Apply one step of duration ck_fv1_plan_info(plan).dt. */
ck_fv1_status ck_fv1_step(ck_fv1_plan *plan, const double *initial, double *out);

#endif
