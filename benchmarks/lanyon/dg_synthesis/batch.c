#include "burgers_volume_generated.h"

#define DG_SYMBOL_(p, name) inviscid_burgers_1d_p##p##_##name
#define DG_SYMBOL(p, name) DG_SYMBOL_(p, name)
#define PIN(name) DG_SYMBOL(DEGREE, name)
#define BATCH_SYMBOL_(p, name) ck_burgers_volume_batch_p##p##_##name
#define BATCH_SYMBOL(p, name) BATCH_SYMBOL_(p, name)
#define SYMBOL(name) BATCH_SYMBOL(DEGREE, name)

#define main SYMBOL(driver_stub)
#if DEGREE == 1
#include "inviscid_burgers_1d_dg_p1.c"
#elif DEGREE == 2
#include "inviscid_burgers_1d_dg_p2.c"
#else
#error "Unsupported degree"
#endif
#undef main

/* Include the original native volume implementation for inlining. Separate
 * these driver names from the actual correctness build's driver exports. */
#define burgers_dg_native SYMBOL(original_components)
#define burgers_dg_residual SYMBOL(original_residual)
#define burgers_dg_solve_with SYMBOL(original_solve_with)
#define ck_burgers_dg_solve SYMBOL(original_solve)
#include "burgers_dg.c"
#undef ck_burgers_dg_solve
#undef burgers_dg_solve_with
#undef burgers_dg_residual
#undef burgers_dg_native

typedef PIN(modal_dg_state) volume_input;
typedef PIN(modal_dg_volume_integral) volume_output;

_Static_assert(sizeof(volume_input) == (DEGREE + 1) * sizeof(double), "Unexpected input stride");
_Static_assert(sizeof(volume_output) == (DEGREE + 1) * sizeof(double), "Unexpected output stride");

static inline void synthesized_cell(const volume_input *restrict q, volume_output *restrict out)
{
#if DEGREE == 1
    ck_burgers_volume_p1(q->dg_state_f_0, q->dg_state_f_1,
                         &out->dg_volume_integral_f_0, &out->dg_volume_integral_f_1);
#else
    ck_burgers_volume_p2(q->dg_state_f_0, q->dg_state_f_1, q->dg_state_f_2,
                         &out->dg_volume_integral_f_0, &out->dg_volume_integral_f_1,
                         &out->dg_volume_integral_f_2);
#endif
}

static inline void native_cell(const volume_input *restrict q, volume_output *restrict out)
{
#if DEGREE == 1
    const ck_burgers_dg_cell v = volume(1, (ck_burgers_dg_cell){{q->dg_state_f_0, q->dg_state_f_1, 0}});
#else
    const ck_burgers_dg_cell v = volume(2, (ck_burgers_dg_cell){{q->dg_state_f_0, q->dg_state_f_1,
                                                               q->dg_state_f_2}});
    out->dg_volume_integral_f_2 = v.mode[2];
#endif
    out->dg_volume_integral_f_0 = v.mode[0];
    out->dg_volume_integral_f_1 = v.mode[1];
}

static inline void pinned_cell(const volume_input *restrict q, volume_output *restrict out)
{
    const inviscid_burgers_1d_coordinates coordinates = {0};
    const inviscid_burgers_1d_parameters parameters = {};
    PIN(modal_dg_x_volume_integral)(&coordinates, &parameters, q, out);
}

#define DEFINE_BATCH(name)                                                       \
    void SYMBOL(name)(size_t cells, const void *restrict input, void *restrict output) \
    {                                                                            \
        const volume_input *restrict q = input;                                  \
        volume_output *restrict out = output;                                    \
        for (size_t i = 0; i < cells; ++i) {                                     \
            name##_cell(q + i, out + i);                                         \
        }                                                                        \
    }

DEFINE_BATCH(synthesized)
DEFINE_BATCH(native)
DEFINE_BATCH(pinned)
