/* Benchmark translation unit only. The solver's private constructor and
 * the upstream component calls come from the two unmodified source files. */
#define _POSIX_C_SOURCE 200809L
#include <time.h>
#include "../../solver/ck_ad2.c"
#include "adapter.c"

static struct cell_weights upstream_weights(double D, double n, double dt, double mu,
                                            double east, double west,
                                            double north, double south)
{
    (void)mu;
    const double h = 1/n, scale = dt*n;
    const double dc = basis(0,east,D,h,1,0) - basis(0,west,D,h,0,1)
                    + basis(1,north,D,h,1,0) - basis(1,south,D,h,0,1);
    return (struct cell_weights){
        1-scale*dc, -scale*basis(0,east,D,h,0,1), scale*basis(0,west,D,h,1,0),
        -scale*basis(1,north,D,h,0,1), scale*basis(1,south,D,h,1,0)
    };
}

static uint64_t now_ns(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) return 0;
    return (uint64_t)t.tv_sec*1000000000 + (uint64_t)t.tv_nsec;
}

/* Shared call site for both coefficient builders in both conditions.
 * Four timestamps bracket construction, application and disposal. */
int matched_solve(int method, int reuse, const ck_ad2_config *cfg,
                  const double *input, const double *other, double *out,
                  ck_ad2_info *info, uint64_t *stamp)
{
    if ((method != 0 && method != 1) || (reuse != 0 && reuse != 1) ||
        !info || !stamp || !input || !out || (reuse && !other)) return CK_AD2_INVALID;
    weight_builder builder = method ? upstream_weights : centered_weights;
    ck_ad2_plan *p = NULL;
    stamp[0] = now_ns();
    int rc = create_plan(cfg, &p, builder);
    if (rc) return rc;
    *info = ck_ad2_plan_info(p);
    stamp[1] = now_ns();
    if (reuse) {
        rc = ck_ad2_solve(p, other, out);
        if (rc) goto done;
        for (size_t i=0; i<p->field_values; ++i) out[i] = NAN;
        stamp[1] = now_ns();
    }
    rc = ck_ad2_solve(p, input, out);
    stamp[2] = now_ns();
done:
    ck_ad2_plan_destroy(p);
    stamp[3] = now_ns();
    if (rc) return rc;
    for (int i=0; i<3; ++i)
        if (!stamp[i] || stamp[i] > stamp[i+1]) return CK_AD2_INVALID;
    return stamp[2] > stamp[1] ? CK_AD2_OK : CK_AD2_INVALID;
}
