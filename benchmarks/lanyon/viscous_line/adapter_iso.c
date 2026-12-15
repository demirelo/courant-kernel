#ifndef CK_VISCOUS_LINE_ISO_PIN
#error Define CK_VISCOUS_LINE_ISO_PIN to the pinned isotropic viscous Burgers file
#endif
#define VL_PIN_PATH CK_VISCOUS_LINE_ISO_PIN
#define VL_PIN_PREFIX viscous_burgers_iso_1d
#define VL_API_PREFIX ck_viscous_line_iso
#define VL_PIN_MAIN ck_viscous_line_iso_unused_pin_main
#include "adapter_pin.inc"

#include "viscous_line_generated.h"

void ck_viscous_line_generated_probe(
    double viscosity, double x_left, double x_right, double previous, double center,
    double next, double left, double right, ck_viscous_line_probe_result *out)
{
    if (out == NULL) {
        return;
    }
    const double inverse_dx = 1.0 / (x_right - x_left);
    out->parameter_valid = isfinite(viscosity) && viscosity > 0.0;
    ck_vl_generated_reconstruct(previous, center, next, &out->trace_left, &out->trace_right);
    out->flux = ck_vl_generated_flux(center);
    ck_vl_generated_waves(left, right, &out->minus, &out->plus);
    out->interface_state = 0.5 * (left + right);
    out->gradient = (right - left) * inverse_dx;
    out->viscous_flux = ck_vl_generated_diffusion(viscosity, inverse_dx, left, right);
}
