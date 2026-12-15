#ifndef CK_VISCOUS_GRIDS_ADAPTER_H
#define CK_VISCOUS_GRIDS_ADAPTER_H

#include "viscous_grids.h"

typedef struct {
    int parameter_valid;
    double trace_left, trace_right, flux, minus, plus, interface_state, gradient[3], viscous_flux;
} ck_viscous_grids_probe_result;

#define CK_VG_SOLVE_DECL(provider)                                        \
    ck_viscous_grids_status ck_viscous_grids_##provider##_solve(            \
        const ck_viscous_grids_config *config, const double *initial,      \
        double *out, ck_viscous_grids_stats *stats,                       \
        ck_viscous_grids_observer observer, void *context);                \
    ck_viscous_grids_status ck_viscous_grids_##provider##_solve_observed(   \
        const ck_viscous_grids_config *config, const double *initial,      \
        double *out, ck_viscous_grids_stats *stats,                       \
        ck_viscous_grids_stage_observer observer, void *context)

CK_VG_SOLVE_DECL(public_raw);
CK_VG_SOLVE_DECL(public_guarded);
#undef CK_VG_SOLVE_DECL

/* Face i connects i to the next cell along axis. The x-fast field has n^d cells. */
#define CK_VG_PROBE_DECL(provider)                                       \
    int ck_viscous_grids_##provider##_probe(                              \
        size_t d, size_t n, double viscosity, size_t axis,                 \
        const double *field, size_t i, ck_viscous_grids_probe_result *out)

CK_VG_PROBE_DECL(generated);
CK_VG_PROBE_DECL(raw);
CK_VG_PROBE_DECL(guarded);
#undef CK_VG_PROBE_DECL

#endif
