#include "ck_ad3.h"
#include "public_adapter.h"

enum { DIRECT, FOURIER, PUBLIC_DERIVED };
enum { ISOTROPIC, FULL_TENSOR };

typedef struct {
    ck_ad3_config solve;
    int tensor;
} timing_config;

int ck_ad3_timing_dispatch(int provider, const void *opaque_config, const double *initial,
                           double *out, void *opaque_stats)
{
    const timing_config *config = opaque_config;
    ck_ad3_stats *stats = opaque_stats;
    if (provider == PUBLIC_DERIVED) {
        if (config->tensor == ISOTROPIC)
            return ck_ad3_public_iso_solve(&config->solve, initial, out, stats);
        return ck_ad3_public_full_solve(&config->solve, initial, out, stats);
    }
    return ck_ad3_solve(&config->solve, provider == DIRECT ? CK_AD3_REPEAT : CK_AD3_FOURIER,
                       initial, out, stats);
}

int ck_ad3_timing_count_public(const timing_config *config, const double *initial, double *out,
                               ck_ad3_stats *stats, size_t *impulse_count)
{
    if (config->tensor == ISOTROPIC)
        return ck_ad3_public_iso_solve_counted(&config->solve, initial, out, stats, impulse_count);
    return ck_ad3_public_full_solve_counted(&config->solve, initial, out, stats, impulse_count);
}
