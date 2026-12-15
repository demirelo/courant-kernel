#ifndef CK_CAVITY3_H
#define CK_CAVITY3_H

#include "pec.h"

typedef struct ck_cavity3_plan ck_cavity3_plan;

/* Smooth vacuum PHM on [-1,1]^2 with PEC walls and unit speeds. Use at
 * least two cells per axis and a positive summed Courant limit <= 0.4. */
ck_pec_status ck_cavity3_plan_create(size_t n, double final_time, double cfl,
                                    ck_cavity3_plan **out);
ck_pec_info ck_cavity3_plan_info(const ck_cavity3_plan *plan);
void ck_cavity3_plan_destroy(ck_cavity3_plan *plan);

/* Fields contain n*n cell averages in y*n+x order. The input may alias
 * the output. An optional observer receives the initial field and each
 * completed step. It must not solve with the same plan or modify the field. */
ck_pec_status ck_cavity3_solve(ck_cavity3_plan *plan, const ck_pec_state *initial,
                              ck_pec_state *out, ck_pec_observer observer, void *context);

#endif
