#define main lanyon_advection_diffusion_unused_main
#include <advection_diffusion_iso_1d.c>
#undef main

#define LA(name) advection_diffusion_iso_1d_##name
#define FV1_EULER lanyon_advection_diffusion_euler
#define FV1_DIFFUSION 1
#include "lanyon_spatial.h"
