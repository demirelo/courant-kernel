#ifndef CK_MHD1_INTERNAL_H
#define CK_MHD1_INTERNAL_H

#include "mhd1.h"

typedef struct {
    double pressure;
    double inv_rho;
    double magnetic_sq;
    double speed;
} mhd1_properties;

typedef void (*mhd1_flux_fn)(const ck_mhd1_state *, double, const mhd1_properties *, ck_mhd1_state *);
typedef void (*mhd1_recon_fn)(const ck_mhd1_state *, const ck_mhd1_state *, const ck_mhd1_state *,
                             double, ck_mhd1_state *, ck_mhd1_state *);

ck_mhd1_status mhd1_create(const ck_mhd1_config *cfg, ck_mhd1_plan **out,
                           mhd1_flux_fn flux, mhd1_recon_fn reconstruct);

void mhd1_minmod(const ck_mhd1_state *west, const ck_mhd1_state *q, const ck_mhd1_state *east,
                 double gamma, ck_mhd1_state *left, ck_mhd1_state *right);
void mhd1_lf_waves(const ck_mhd1_state *left, const ck_mhd1_state *right,
                   const ck_mhd1_state *flux_left, const ck_mhd1_state *flux_right,
                   double speed, ck_mhd1_state *minus, ck_mhd1_state *plus);

#endif
