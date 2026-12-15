#ifndef CK_VISCOUS_GRIDS_2D_PIN
#error Define CK_VISCOUS_GRIDS_2D_PIN to the pinned isotropic viscous Burgers file
#endif
#define ADAPTER_D 2
#define VG_PIN_PATH CK_VISCOUS_GRIDS_2D_PIN
#define VG_PIN_PREFIX viscous_burgers_iso_2d
#define VG_API_PREFIX ck_viscous_grids_2d
#define VG_PIN_MAIN ck_viscous_grids_2d_unused_pin_main
#include "adapter_pin.inc"
