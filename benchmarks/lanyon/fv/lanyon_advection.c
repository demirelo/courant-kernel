#define main lanyon_advection_unused_main
#include <linear_advection_1d.c>
#undef main

#define LA(name) linear_advection_1d_##name
#define FV1_EULER lanyon_advection_euler
#define FV1_DIFFUSION 0
#include "lanyon_spatial.h"
