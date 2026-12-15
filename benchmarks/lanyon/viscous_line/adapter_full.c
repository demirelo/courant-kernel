#ifndef CK_VISCOUS_LINE_FULL_PIN
#error Define CK_VISCOUS_LINE_FULL_PIN to the pinned full viscous Burgers file
#endif
#define VL_PIN_PATH CK_VISCOUS_LINE_FULL_PIN
#define VL_PIN_PREFIX viscous_burgers_full_1d
#define VL_API_PREFIX ck_viscous_line_full
#define VL_PIN_MAIN ck_viscous_line_full_unused_pin_main
#include "adapter_pin.inc"
