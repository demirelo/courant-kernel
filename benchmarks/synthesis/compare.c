/* One translation unit, both coefficient sources, both algorithms.
 * matched.c contains the pinned Lanyon adapter and the ordinary AD2 solver. */
#include "../ad2/matched.c"
#define CK_SYNTH_AD2_INCLUDED
#include "../../solver/ck_synth.c"

/* Asymmetric test-only weights with unit sum, unrelated to the flow.
 * A solver which infers coefficients again from the PDE fails this test. */
static struct cell_weights test_weights(double D, double n, double dt, double mu,
                                        double e, double w, double u, double s)
{
    (void)D; (void)n; (void)dt; (void)mu;
    (void)e; (void)w; (void)u; (void)s;
    return (struct cell_weights){.5, .25, .125, .09375, .03125};
}

int synth_measure(int source, int repeat, int reuse, const ck_ad2_config *cfg,
                  const double *q, const double *other, double *out,
                  ck_synth_info *info, uint64_t *stamp)
{
    if (source<0 || source>2 || !q || !other || !out || !info || !stamp)
        return CK_AD2_INVALID;
    weight_builder build = source==0 ? centered_weights :
                           source==1 ? upstream_weights : test_weights;
    ck_synth_plan *p = NULL;
    stamp[0] = now_ns();
    int rc = ck_synth_create_with_builder(cfg, repeat ? CK_SYNTH_REPEAT_ONLY : CK_SYNTH_AUTO,
                                          build, &p);
    if (rc) return rc;
    stamp[1] = now_ns();
    stamp[2] = stamp[3] = stamp[1];
    if (reuse) {
        rc = ck_synth_solve(p,other,out);
        stamp[2] = now_ns();
        if (rc) goto done;
        ck_synth_info warm = ck_synth_plan_info(p);
        if (warm.last_used != warm.selected) { rc=CK_AD2_INVALID; goto done; }
        for (size_t i=0; i<cfg->n*cfg->n*cfg->batch; ++i) out[i]=NAN;
        stamp[3] = now_ns();
    }
    rc = ck_synth_solve(p,q,out);
    stamp[4] = now_ns();
    *info = ck_synth_plan_info(p);
done:
    ck_synth_plan_destroy(p);
    stamp[5] = now_ns();
    if (rc) return rc;
    for (int i=0;i<5;++i)
        if (!stamp[i] || stamp[i]>stamp[i+1]) return CK_AD2_INVALID;
    return CK_AD2_OK;
}
