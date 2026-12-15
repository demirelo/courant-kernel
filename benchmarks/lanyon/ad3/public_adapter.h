#ifndef CK_AD3_PUBLIC_ADAPTER_H
#define CK_AD3_PUBLIC_ADAPTER_H

#include "ck_ad3_internal.h"

/* Each raw face reads two normal states, then four states per transverse
 * direction in increasing physical-axis order. The transverse block is
 * left low/high, right low/high. Outputs are gradients in physical order,
 * the two advective fluxes and the diffusive flux. Lower-dimensional
 * builds export only this face function under their variant tag. */
#define CK_AD3_DECLARE_PUBLIC(tag) \
    ck_ad3_status ck_ad3_public_##tag##_face(const ck_ad3_config *cfg, int axis, \
                                          const double *states, double *out); \
    ck_ad3_status ck_ad3_public_##tag##_raw_solve(const ck_ad3_config *cfg, const double *input, \
                                               double *out, ck_ad3_stats *stats); \
    ck_ad3_status ck_ad3_public_##tag##_solve(const ck_ad3_config *cfg, const double *input, \
                                           double *out, ck_ad3_stats *stats); \
    ck_ad3_status ck_ad3_public_##tag##_solve_counted(const ck_ad3_config *cfg, const double *input, \
                                                   double *out, ck_ad3_stats *stats, size_t *impulses); \
    ck_ad3_status ck_ad3_public_##tag##_raw_delta(const ck_ad3_config *cfg, const double *input, double *delta); \
    ck_ad3_status ck_ad3_public_##tag##_probe(const ck_ad3_config *cfg, ck_ad3_row *row, size_t *impulses)

CK_AD3_DECLARE_PUBLIC(iso);
CK_AD3_DECLARE_PUBLIC(full);
#undef CK_AD3_DECLARE_PUBLIC

#endif
