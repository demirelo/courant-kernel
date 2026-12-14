#ifndef CK_MX2_H
#define CK_MX2_H

#include <stddef.h>

enum {
    CK_MX2_EX,
    CK_MX2_EY,
    CK_MX2_EZ,
    CK_MX2_BX,
    CK_MX2_BY,
    CK_MX2_BZ,
    CK_MX2_COMPONENTS
};

typedef struct {
    double v[CK_MX2_COMPONENTS];
} ck_mx2_state;

typedef struct ck_mx2_plan ck_mx2_plan;

typedef enum {
    CK_MX2_OK = 0,
    CK_MX2_INVALID,
    CK_MX2_ALLOC,
    CK_MX2_NONFINITE
} ck_mx2_status;

typedef struct {
    size_t n;
    size_t steps;
    double dt;
    double cfl;
} ck_mx2_info;

typedef void (*ck_mx2_observer)(size_t step, const ck_mx2_state *field, size_t cells, void *context);

/* Vacuum Maxwell at c=1 on a periodic n by n unit square. The sum of
 * directional Courant numbers is at most cfl, which must be in (0, 0.4]. */
ck_mx2_status ck_mx2_plan_create(size_t n, double final_time, double cfl, ck_mx2_plan **out);
ck_mx2_info ck_mx2_plan_info(const ck_mx2_plan *plan);
void ck_mx2_plan_destroy(ck_mx2_plan *plan);

/* Each field contains n*n states ordered by y*n+x. Input may alias output.
 * The plan reuses its scratch space and supports one solve at a time. */
ck_mx2_status ck_mx2_solve(ck_mx2_plan *plan, const ck_mx2_state *initial, ck_mx2_state *out);
ck_mx2_status ck_mx2_solve_observed(ck_mx2_plan *plan, const ck_mx2_state *initial, ck_mx2_state *out,
                                  ck_mx2_observer observer, void *context);

#endif
