#ifndef CK_MX2_INTERNAL_H
#define CK_MX2_INTERNAL_H

#include "mx2.h"

enum mx2_axis { MX2_X, MX2_Y };

typedef void (*mx2_euler)(ck_mx2_plan *, const ck_mx2_state *, ck_mx2_state *);

struct ck_mx2_plan {
    ck_mx2_info info;
    size_t cells;
    double scale;
    mx2_euler euler;
    ck_mx2_state *scratch;
    ck_mx2_state *left;
    ck_mx2_state *right;
    ck_mx2_state *minus;
    ck_mx2_state *plus;
    ck_mx2_state *current;
    ck_mx2_state *stage;
    ck_mx2_state *next;
};

ck_mx2_status mx2_create_with_euler(size_t n, double final_time, double cfl, mx2_euler euler,
                                   ck_mx2_plan **out);

static inline ck_mx2_state mx2_characteristics(enum mx2_axis axis, ck_mx2_state q)
{
    ck_mx2_state z = {{0}};
    if (axis == MX2_X) {
        z.v[CK_MX2_EY] = q.v[CK_MX2_EY] + q.v[CK_MX2_BZ];
        z.v[CK_MX2_BZ] = q.v[CK_MX2_EY] - q.v[CK_MX2_BZ];
        z.v[CK_MX2_EZ] = q.v[CK_MX2_EZ] - q.v[CK_MX2_BY];
        z.v[CK_MX2_BY] = q.v[CK_MX2_EZ] + q.v[CK_MX2_BY];
    } else {
        z.v[CK_MX2_EX] = q.v[CK_MX2_EX] - q.v[CK_MX2_BZ];
        z.v[CK_MX2_BZ] = q.v[CK_MX2_EX] + q.v[CK_MX2_BZ];
        z.v[CK_MX2_EZ] = q.v[CK_MX2_EZ] + q.v[CK_MX2_BX];
        z.v[CK_MX2_BX] = q.v[CK_MX2_EZ] - q.v[CK_MX2_BX];
    }
    return z;
}

static inline ck_mx2_state mx2_transverse(enum mx2_axis axis, ck_mx2_state z)
{
    ck_mx2_state q = {{0}};
    if (axis == MX2_X) {
        q.v[CK_MX2_EY] = 0.5 * (z.v[CK_MX2_EY] + z.v[CK_MX2_BZ]);
        q.v[CK_MX2_BZ] = 0.5 * (z.v[CK_MX2_EY] - z.v[CK_MX2_BZ]);
        q.v[CK_MX2_EZ] = 0.5 * (z.v[CK_MX2_EZ] + z.v[CK_MX2_BY]);
        q.v[CK_MX2_BY] = 0.5 * (z.v[CK_MX2_BY] - z.v[CK_MX2_EZ]);
    } else {
        q.v[CK_MX2_EX] = 0.5 * (z.v[CK_MX2_EX] + z.v[CK_MX2_BZ]);
        q.v[CK_MX2_BZ] = 0.5 * (z.v[CK_MX2_BZ] - z.v[CK_MX2_EX]);
        q.v[CK_MX2_EZ] = 0.5 * (z.v[CK_MX2_EZ] + z.v[CK_MX2_BX]);
        q.v[CK_MX2_BX] = 0.5 * (z.v[CK_MX2_EZ] - z.v[CK_MX2_BX]);
    }
    return q;
}

#endif
