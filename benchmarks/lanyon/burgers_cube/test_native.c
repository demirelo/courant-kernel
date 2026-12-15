/* Contract and rollback checks for the x-fast periodic cube. */
#include "../../../solver/burgers_cube.h"

#undef NDEBUG
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

static int stop_at_second_euler(size_t step, int phase, const double *q, size_t cells, void *ctx)
{
    size_t *callbacks = ctx;
    assert(step <= 1 && q && cells == 27);
    assert((size_t)phase == (*callbacks)++);
    return phase == CK_BURGERS_CUBE_EULER2;
}

int main(void)
{
    ck_burgers_cube_config c = {3, 2, 0.025, 1.0};
    ck_burgers_cube_stats stats;
    double q[27], out[27], before[27], buf[28];
    for (size_t i = 0; i < 27; ++i) {
        q[i] = ((int)i - 13) / 16.0;
        before[i] = out[i] = -42;
    }
    size_t calls = 0;
    assert(ck_burgers_cube_solve_observed(&c, q, out, &stats, stop_at_second_euler, &calls) ==
           CK_BURGERS_CUBE_ABORTED);
    assert(calls == 3 && memcmp(out, before, sizeof(out)) == 0);
    c.n = SIZE_MAX;
    assert(ck_burgers_cube_solve(&c, q, out, &stats, NULL, NULL) == CK_BURGERS_CUBE_INVALID);
    c.n = 3;
    c.dt = 0.05;
    assert(ck_burgers_cube_solve(&c, q, out, &stats, NULL, NULL) == CK_BURGERS_CUBE_STABILITY);
    c.dt = 0.025;
    q[13] = NAN;
    assert(ck_burgers_cube_solve(&c, q, out, &stats, NULL, NULL) == CK_BURGERS_CUBE_NONFINITE);
    q[13] = 1.25;
    assert(ck_burgers_cube_solve(&c, q, out, &stats, NULL, NULL) == CK_BURGERS_CUBE_INVALID);
    assert(memcmp(out, before, sizeof(out)) == 0);
    q[13] = 0;
    assert(ck_burgers_cube_solve(&c, q, out, &stats, NULL, NULL) == CK_BURGERS_CUBE_OK);
    assert(stats.steps == 2 && stats.rhs_evaluations == 4 && stats.boundary_mass == 0);
    memcpy(buf, q, sizeof(q));
    assert(ck_burgers_cube_solve(&c, buf, buf + 1, &stats, NULL, NULL) == CK_BURGERS_CUBE_OK);
    assert(memcmp(buf + 1, out, sizeof(out)) == 0);
    assert(ck_burgers_cube_solve(&c, q, q, &stats, NULL, NULL) == CK_BURGERS_CUBE_OK);
    assert(memcmp(q, out, sizeof(out)) == 0);
    for (size_t n = 1; n <= 3; ++n) {
        c.n = n;
        assert(ck_burgers_cube_solve(&c, q, out, &stats, NULL, NULL) == CK_BURGERS_CUBE_OK);
    }
    return 0;
}
