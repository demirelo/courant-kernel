#ifndef CK_VLASOV_H
#define CK_VLASOV_H

#include <stddef.h>

enum { CK_VLASOV_MAX_AXES = 6 };

typedef enum {
    CK_VLASOV_OK = 0,
    CK_VLASOV_INVALID,
    CK_VLASOV_ALLOC,
    CK_VLASOV_CFL,
    CK_VLASOV_NONPHYSICAL,
    CK_VLASOV_LIMIT
} ck_vlasov_status;

typedef struct {
    unsigned spatial_dims;
    unsigned velocity_dims;
    int periodic_space;
    size_t cells[CK_VLASOV_MAX_AXES];
    double lower[CK_VLASOV_MAX_AXES];
    double upper[CK_VLASOV_MAX_AXES];
    double charge;
    double particle_mass;
} ck_vlasov_config;

typedef struct {
    size_t steps;
    double reached_time;
    double initial_mass;
    double final_mass;
    double outward[CK_VLASOV_MAX_AXES];
    double min_state;
    double max_cfl;
} ck_vlasov_report;

typedef struct ck_vlasov_plan ck_vlasov_plan;

/* Cell averages use C row-major spatial axes followed by velocity axes.
 * Electric field components are packed per spatial cell in row-major order.
 * The plan owns its copy of the fixed acceleration and all work buffers. */
ck_vlasov_status ck_vlasov_plan_create(const ck_vlasov_config *cfg, const double *electric_field,
                                      ck_vlasov_plan **out);
void ck_vlasov_plan_destroy(ck_vlasov_plan *p);

/* Solve to final_time with SSPRK2 and a CFL sum at most 0.5.
 * Nonperiodic axes have zero inflow. Input and output may alias.
 * On error the output remains unmodified. Use one plan per concurrent call. */
ck_vlasov_status ck_vlasov_solve(ck_vlasov_plan *p, const double *input, double final_time,
                                double *output, ck_vlasov_report *report);

/* Apply the same first Euler stage in isolation, with outward mass by axis. */
ck_vlasov_status ck_vlasov_euler(ck_vlasov_plan *p, const double *input, double dt, double *output,
                                 double outward[CK_VLASOV_MAX_AXES]);

#endif
