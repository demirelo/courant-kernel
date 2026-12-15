#ifndef CK_AD3_INTERNAL_H
#define CK_AD3_INTERNAL_H

#include "ck_ad3.h"

typedef struct {
    double center, minus[3], plus[3], cross[3];
} ck_ad3_row;

/* The callback writes dt times the RHS to a disjoint field. */
typedef void (*ck_ad3_rhs)(const ck_ad3_config *config, const double *input,
                           double *delta, void *context);

/* Coefficients include dt. The cross array uses xy,xz,yz order and
 * stores the ++ corner coefficient. Signs are ++, -- positive and
 * +-, -+ negative relative to that coefficient. */
typedef ck_ad3_status (*ck_ad3_row_builder)(const ck_ad3_config *config, ck_ad3_row *row,
                                            void *context);

ck_ad3_status ck_ad3_solve_repeated_with(const ck_ad3_config *config, const double *initial,
                                       double *out, ck_ad3_stats *stats, ck_ad3_rhs rhs, void *context);

ck_ad3_status ck_ad3_solve_repeated_row_with(const ck_ad3_config *config, const double *initial,
                                           double *out, ck_ad3_stats *stats, ck_ad3_row_builder build,
                                           void *context);

typedef struct {
    /* Dimensionless coefficients for dt times the spatial operator. */
    double diffusion[3], advection[3], mixed[3];
} ck_ad3_scaled;

ck_ad3_status ck_ad3_run_fourier(const ck_ad3_config *config, size_t cells, const ck_ad3_scaled *scaled,
                                const double *initial, double *out, ck_ad3_stats *stats);

#endif
