#ifndef CK_MHD2_H
#define CK_MHD2_H

#include <stddef.h>

enum {
    CK_MHD2_RHO, CK_MHD2_MX, CK_MHD2_MY, CK_MHD2_MZ, CK_MHD2_BX, CK_MHD2_BY,
    CK_MHD2_BZ, CK_MHD2_ENERGY, CK_MHD2_PSI, CK_MHD2_COMPONENTS
};

typedef struct { double q[CK_MHD2_COMPONENTS]; } ck_mhd2_state;
typedef struct { size_t n, workers; double final_time; } ck_mhd2_config;
typedef struct {
    size_t steps, retries, flattened, workers;
    double min_density, min_pressure, max_stage_cfl;
} ck_mhd2_report;

typedef enum {
    CK_MHD2_OK = 0, CK_MHD2_INVALID, CK_MHD2_ALLOC, CK_MHD2_INADMISSIBLE,
    CK_MHD2_NONFINITE, CK_MHD2_STEP_FAILED, CK_MHD2_LIMIT
} ck_mhd2_status;

typedef void (*ck_mhd2_observer)(size_t step, double time, const ck_mhd2_state *field,
                                 size_t cells, void *context);

/* Advance conservative ideal MHD on the periodic unit square with gamma
 * 5/3, mu0=1, c_h=3, hyperbolic cleaning, and zero damping. Fields are
 * row-major in y*n+x order. These functions write output and report on
 * success. Input may alias output. Apple uses the requested partition
 * count, up to 64. Other builds are serial. */
ck_mhd2_status ck_mhd2_solve(const ck_mhd2_config *config, const ck_mhd2_state *initial,
                             ck_mhd2_state *output, ck_mhd2_report *report);

/* The observer sees the initial state and each accepted complete step.
 * Its field pointer is valid during the call. An observer must leave the
 * state and floating-point environment intact. */
ck_mhd2_status ck_mhd2_solve_observed(const ck_mhd2_config *config, const ck_mhd2_state *initial,
                                      ck_mhd2_state *output, ck_mhd2_report *report,
                                      ck_mhd2_observer observer, void *context);

#endif
