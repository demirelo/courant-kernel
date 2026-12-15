#ifndef CK_VISCOUS_LINE_ADAPTER_H
#define CK_VISCOUS_LINE_ADAPTER_H

#include "viscous_line.h"

typedef struct {
    int parameter_valid;
    double trace_left, trace_right, flux, minus, plus, interface_state, gradient, viscous_flux;
} ck_viscous_line_probe_result;

#define CK_VL_SOLVE_DECL(provider)                                        \
    ck_viscous_line_status ck_viscous_line_##provider##_solve(              \
        const ck_viscous_line_config *config, const double *initial,       \
        double *out, ck_viscous_line_stats *stats,                          \
        ck_viscous_line_observer observer, void *context);                  \
    ck_viscous_line_status ck_viscous_line_##provider##_solve_observed(     \
        const ck_viscous_line_config *config, const double *initial,       \
        double *out, ck_viscous_line_stats *stats,                          \
        ck_viscous_line_stage_observer observer, void *context)

CK_VL_SOLVE_DECL(iso_raw);
CK_VL_SOLVE_DECL(iso_guarded);
CK_VL_SOLVE_DECL(full_raw);
CK_VL_SOLVE_DECL(full_guarded);
#undef CK_VL_SOLVE_DECL

/* Reconstruction uses previous/center/next. Interface calculations use
 * left/right and unwrapped coordinates. Flux uses center. */
#define CK_VL_PROBE_DECL(provider)                                       \
    void ck_viscous_line_##provider##_probe(                              \
        double viscosity, double x_left, double x_right, double previous, \
        double center, double next, double left, double right,            \
        ck_viscous_line_probe_result *out)

CK_VL_PROBE_DECL(generated);
CK_VL_PROBE_DECL(iso_raw);
CK_VL_PROBE_DECL(iso_guarded);
CK_VL_PROBE_DECL(full_raw);
CK_VL_PROBE_DECL(full_guarded);
#undef CK_VL_PROBE_DECL

#endif
