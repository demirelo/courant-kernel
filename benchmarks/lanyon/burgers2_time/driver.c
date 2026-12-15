#include "burgers2_internal.h"
#include "public_adapter.h"

enum { GENERATED, GAUSS, PUBLIC_FACES, PROVIDERS };

static ck_burgers2_components components[2][PROVIDERS];

int ck_burgers2_time_prepare(void)
{
    components[0][GENERATED] = ck_burgers2_ops_generated_p1;
    components[0][GAUSS] = ck_burgers2_ops_gauss_p1;
    components[1][GENERATED] = ck_burgers2_ops_generated_p2;
    components[1][GAUSS] = ck_burgers2_ops_gauss_p2;
    components[0][PUBLIC_FACES] = components[0][GENERATED];
    components[1][PUBLIC_FACES] = components[1][GENERATED];
    components[0][PUBLIC_FACES].trace = ck_burgers2_public_p1_trace;
    components[0][PUBLIC_FACES].face_flux = ck_burgers2_public_p1_face_flux;
    components[1][PUBLIC_FACES].trace = ck_burgers2_public_p2_trace;
    components[1][PUBLIC_FACES].face_flux = ck_burgers2_public_p2_face_flux;
    for (int p = 0; p < 2; ++p) {
        if (components[p][GENERATED].trace != components[p][GAUSS].trace ||
            components[p][GENERATED].face_flux != components[p][GAUSS].face_flux ||
            components[p][GENERATED].volume != components[p][PUBLIC_FACES].volume) {
            return 1;
        }
    }
    return 0;
}

const ck_burgers2_components *ck_burgers2_time_components(int degree, int provider)
{
    return &components[degree - 1][provider];
}

int ck_burgers2_time_dispatch(int provider, const void *setup, const double *initial,
                              double *out, void *observed)
{
    const ck_burgers2_config config = *(const ck_burgers2_config *)setup;
    if (config.degree < 1 || config.degree > 2 || provider < 0 || provider >= PROVIDERS) {
        return CK_BURGERS2_INVALID;
    }
    return ck_burgers2_solve_with(config, &components[config.degree - 1][provider], initial, out, observed);
}
