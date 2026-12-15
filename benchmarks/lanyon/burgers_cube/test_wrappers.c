/* Run the public wrapper contracts with the same arguments as CK. */
#include "adapter.h"
#undef NDEBUG
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

typedef ck_burgers_cube_status (*solve_fn)(const ck_burgers_cube_config *, const double *, double *,
                                           ck_burgers_cube_stats *, ck_burgers_cube_observer, void *);

static int stop(size_t step, const double *q, const double *euler,
                const ck_burgers_cube_stats *stats, void *ctx)
{
    (void)ctx;
    assert(q && stats && stats->steps == step);
    assert((step == 0) == (euler == NULL));
    return step > 0;
}

static void contracts(solve_fn solve)
{
    double q[27], output[27], before[27];
    for (size_t i = 0; i < 27; ++i) {
        q[i] = (i + 1) / 32.0;
        output[i] = before[i] = -19;
    }
    ck_burgers_cube_stats stats;
    ck_burgers_cube_config c = {0, 2, 0.025, 1};
    assert(solve(&c, q, output, &stats, NULL, NULL) == CK_BURGERS_CUBE_INVALID);
    c.n = 3;
    c.dt = -0.025;
    assert(solve(&c, q, output, &stats, NULL, NULL) == CK_BURGERS_CUBE_INVALID);
    c.dt = nextafter(1.0 / (9 * c.n), INFINITY);
    assert(solve(&c, q, output, &stats, NULL, NULL) == CK_BURGERS_CUBE_STABILITY);
    c.dt = 0.025;
    assert(solve(&c, q, output, &stats, stop, NULL) == CK_BURGERS_CUBE_ABORTED);
    assert(memcmp(output, before, sizeof(output)) == 0);
    assert(solve(&c, q, output, &stats, NULL, NULL) == CK_BURGERS_CUBE_OK);
    assert(stats.steps == 2 && stats.rhs_evaluations == 4);
    for (size_t i = 0; i < 27; ++i) {
        assert(isfinite(output[i]) && output[i] > 0 && output[i] <= 1);
    }
}

int main(void)
{
    contracts(ck_burgers_cube_solve);
    contracts(ck_burgers_cube_public_guarded_solve);
    contracts(ck_burgers_cube_public_raw_solve);
    return 0;
}
