#ifndef CK_MHD1_H
#define CK_MHD1_H

#include <stddef.h>

enum { CK_MHD1_RHO, CK_MHD1_MX, CK_MHD1_MY, CK_MHD1_MZ, CK_MHD1_BX, CK_MHD1_BY,
       CK_MHD1_BZ, CK_MHD1_E, CK_MHD1_FIELDS };

typedef struct { double u[CK_MHD1_FIELDS]; } ck_mhd1_state;
typedef struct ck_mhd1_plan ck_mhd1_plan;

typedef enum {
    CK_MHD1_OK = 0,
    CK_MHD1_INVALID,
    CK_MHD1_ALLOC,
    CK_MHD1_NONPHYSICAL,
    CK_MHD1_NONFINITE,
    CK_MHD1_LIMIT
} ck_mhd1_status;

typedef struct {
    size_t cells;
    double length;
    double gamma;
    double final_time;
} ck_mhd1_config;

typedef struct {
    size_t steps;
    size_t retries;
    size_t flattened;
    double reached_time;
    double min_density;
    double min_pressure;
    double max_accepted_cfl;
    ck_mhd1_state boundary_change;
} ck_mhd1_report;

/* The fixed normal field must be uniform in the initial data. The solver
 * uses outflow ghosts, minmod, local Lax–Friedrichs and SSPRK2 at CFL 0.35.
 * The report describes the accepted time interval and all attempts.
 * An error leaves the output field intact. Input and output may alias. */
ck_mhd1_status ck_mhd1_plan_create(const ck_mhd1_config *cfg, ck_mhd1_plan **out);
void ck_mhd1_plan_destroy(ck_mhd1_plan *p);
ck_mhd1_status ck_mhd1_solve(ck_mhd1_plan *p, const ck_mhd1_state *input,
                            ck_mhd1_state *out, ck_mhd1_report *report);

/* Return the physical x-flux, pressure and maximum absolute wave speed. */
ck_mhd1_status ck_mhd1_flux_speed(const ck_mhd1_state *q, double gamma,
                                 ck_mhd1_state *flux, double *speed, double *pressure);

#endif
