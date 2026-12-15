#ifndef CK_EULER_H
#define CK_EULER_H

#include <stddef.h>

typedef struct { double q[4]; } ck_euler_state;

typedef struct {
    size_t nx, ny;
    double final_time;
    size_t workers;
} ck_euler_config;

typedef struct {
    size_t steps, retries, flattened, workers;
    double min_density, min_pressure, max_stage_cfl;
    double boundary_change[4];
} ck_euler_report;

typedef enum {
    CK_EULER_OK = 0,
    CK_EULER_INVALID,
    CK_EULER_ALLOC,
    CK_EULER_INADMISSIBLE,
    CK_EULER_STEP_FAILED
} ck_euler_status;

/*
 * Advance ideal-gas Euler with gamma 1.4 and copied outflow ghosts on the
 * unit square. Fields are row-major [rho, rho*u, rho*v, energy] in each cell.
 * Initial and output can alias. Output and report change only on success.
 * Apple builds can dispatch up to 64 work partitions. Other builds are serial.
 */
ck_euler_status ck_euler_solve(const ck_euler_config *config, const ck_euler_state *initial,
                               ck_euler_state *output, ck_euler_report *report);

#endif
