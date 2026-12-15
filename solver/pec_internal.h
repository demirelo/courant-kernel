#ifndef CK_PEC_INTERNAL_H
#define CK_PEC_INTERNAL_H

#include "pec.h"

enum pec_axis { PEC_X, PEC_Y };
typedef void (*pec_euler)(ck_pec_plan *plan, const ck_pec_state *restrict q,
                          ck_pec_state *restrict out);

struct ck_pec_plan {
    ck_pec_info info;
    size_t cells;
    double scale;
    pec_euler euler;
    ck_pec_state *scratch, *current, *stage, *next, *left, *right;
};

ck_pec_status pec_create_with_euler(size_t n, double final_time, double cfl, pec_euler euler,
                                    ck_pec_plan **out);

static inline ck_pec_state pec_reflect(enum pec_axis axis, ck_pec_state q)
{
    if (axis == PEC_X) {
        q.v[CK_PEC_EY] = -q.v[CK_PEC_EY];
        q.v[CK_PEC_BX] = -q.v[CK_PEC_BX];
    } else {
        q.v[CK_PEC_EX] = -q.v[CK_PEC_EX];
        q.v[CK_PEC_BY] = -q.v[CK_PEC_BY];
    }
    q.v[CK_PEC_EZ] = -q.v[CK_PEC_EZ];
    q.v[CK_PEC_PHI] = -q.v[CK_PEC_PHI];
    return q;
}

static inline ck_pec_state pec_flux(enum pec_axis axis, ck_pec_state q)
{
    if (axis == PEC_X) {
        return (ck_pec_state){{q.v[CK_PEC_PHI], q.v[CK_PEC_BZ], -q.v[CK_PEC_BY], q.v[CK_PEC_PSI],
                               -q.v[CK_PEC_EZ], q.v[CK_PEC_EY], q.v[CK_PEC_EX], q.v[CK_PEC_BX]}};
    }
    return (ck_pec_state){{-q.v[CK_PEC_BZ], q.v[CK_PEC_PHI], q.v[CK_PEC_BX], q.v[CK_PEC_EZ],
                           q.v[CK_PEC_PSI], -q.v[CK_PEC_EX], q.v[CK_PEC_EY], q.v[CK_PEC_BY]}};
}

/* Each direction pairs four components. For every pair (a,b) of the
 * signed flux permutation, the two amplitudes are a+b and a-b. */
static inline ck_pec_state pec_characteristics(enum pec_axis axis, ck_pec_state q)
{
    const ck_pec_state f = pec_flux(axis, q);
    const size_t four = axis == PEC_X ? CK_PEC_BX : CK_PEC_BY;
    return (ck_pec_state){{q.v[0] + f.v[0], q.v[1] + f.v[1], q.v[2] + f.v[2],
                           q.v[four] + f.v[four], q.v[0] - f.v[0], q.v[1] - f.v[1],
                           q.v[2] - f.v[2], q.v[four] - f.v[four]}};
}

static inline ck_pec_state pec_physical(enum pec_axis axis, ck_pec_state w)
{
    double a[4], b[4];
    for (size_t j = 0; j < 4; ++j) {
        a[j] = 0.5 * (w.v[j] + w.v[j + 4]);
        b[j] = 0.5 * (w.v[j] - w.v[j + 4]);
    }
    if (axis == PEC_X) {
        return (ck_pec_state){{a[0], a[1], a[2], a[3], -b[2], b[1], b[0], b[3]}};
    }
    return (ck_pec_state){{a[0], a[1], a[2], b[2], a[3], -b[0], b[1], b[3]}};
}

#endif
