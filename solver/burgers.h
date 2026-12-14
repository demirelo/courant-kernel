#ifndef CK_BURGERS_H
#define CK_BURGERS_H

#include <stddef.h>

typedef struct ck_burgers_plan ck_burgers_plan;

typedef enum {
    CK_BURGERS_OK = 0,
    CK_BURGERS_INVALID,
    CK_BURGERS_ALLOC,
    CK_BURGERS_NONFINITE
} ck_burgers_status;

typedef struct {
    size_t cells;
    double length;
    double speed_bound;
    double final_time;
    double cfl;
    int periodic;
} ck_burgers_config;

typedef struct {
    size_t steps;
    double dx;
    double dt;
} ck_burgers_info;

/* Inviscid Burgers finite volumes on a uniform line, with minmod, local
 * Lax–Friedrichs waves and SSPRK2. Use periodic=1 for a periodic line or
 * periodic=0 for zero-gradient ghost cells. Use 0 < cfl <= 0.3 and an
 * initial maximum absolute cell value no greater than speed_bound. */
ck_burgers_status ck_burgers_plan_create(const ck_burgers_config *cfg, ck_burgers_plan **out);
ck_burgers_info ck_burgers_plan_info(const ck_burgers_plan *p);
void ck_burgers_plan_destroy(ck_burgers_plan *p);

/* Input and output contain config.cells binary64 averages and may alias.
 * An error leaves the output and the last boundary mass report intact. */
ck_burgers_status ck_burgers_solve(ck_burgers_plan *p, const double *input, double *out);
ck_burgers_status ck_burgers_step(ck_burgers_plan *p, const double *input, double *out);

/* Time-integrated inflow minus outflow from the last successful solve or step. */
double ck_burgers_boundary_mass(const ck_burgers_plan *p);

#endif
