#ifndef CK_PEC_H
#define CK_PEC_H

#include <stddef.h>

enum {
    CK_PEC_EX, CK_PEC_EY, CK_PEC_EZ, CK_PEC_BX, CK_PEC_BY, CK_PEC_BZ,
    CK_PEC_PHI, CK_PEC_PSI, CK_PEC_COMPONENTS
};

typedef struct { double v[CK_PEC_COMPONENTS]; } ck_pec_state;
typedef struct ck_pec_plan ck_pec_plan;

typedef enum {
    CK_PEC_OK = 0, CK_PEC_INVALID, CK_PEC_ALLOC, CK_PEC_NONFINITE
} ck_pec_status;

typedef struct { size_t n, steps; double dt, cfl; } ck_pec_info;
typedef void (*ck_pec_observer)(size_t step, const ck_pec_state *field, size_t cells, void *context);

/* Vacuum perfectly hyperbolic Maxwell on the square [-1,1]^2 with PEC
 * walls and unit light and cleaning speeds. CFL is the sum across both
 * directions and must be positive and no greater than 0.4. */
ck_pec_status ck_pec_plan_create(size_t n, double final_time, double cfl, ck_pec_plan **out);
ck_pec_info ck_pec_plan_info(const ck_pec_plan *plan);
void ck_pec_plan_destroy(ck_pec_plan *plan);

/* State arrays contain n*n cells in y*n+x order. PHI cleans electric
 * divergence and PSI cleans magnetic divergence. Input may alias output.
 * The plan reuses its buffers and permits one solve at a time. */
ck_pec_status ck_pec_solve(ck_pec_plan *plan, const ck_pec_state *initial, ck_pec_state *out);
ck_pec_status ck_pec_solve_observed(ck_pec_plan *plan, const ck_pec_state *initial, ck_pec_state *out,
                                  ck_pec_observer observer, void *context);

#endif
