#include <string.h>
#include "../ad2/matched.c"
#define CK_CHEB_AD2_INCLUDED
#include "../../solver/ck_cheb.c"

/* The same binary and full grid for each coefficient source. */
static void save_vector(size_t tracer, size_t degree, const double *v,
                        size_t cells, void *ctx)
{
    (void)tracer;
    memcpy((double *)ctx + degree*cells, v, cells*sizeof(double));
}

int project(int source, int reduced, int reuse, const ck_ad2_config *cfg,
            const ck_cheb_options *opts, const double *q, const double *warm,
            double *out, ck_cheb_info *report, uint64_t *t, double *rows, ck_cheb_tracer_info *detail, double *basis)
{
    if (!cfg || !opts || !q || !warm || !out || !report || !t ||
        cfg->batch!=1 || (unsigned)source>1 || (unsigned)reduced>1 ||
        (unsigned)reuse>1) return CK_AD2_INVALID;
    ck_cheb_plan *p=NULL;
    ck_ad2_plan *a=NULL;
    weight_builder builder=source ? upstream_weights : centered_weights;
    *report=(ck_cheb_info){0};
    t[0]=now_ns();
    int rc=reduced ? ck_cheb_create_with_builder(cfg,opts,&p,builder)
                   : create_plan(cfg,&a,builder);
    if (rc) return rc;
    t[1]=t[2]=t[3]=now_ns();
    if (reuse) {
        rc=reduced ? ck_cheb_solve(p,warm,out) : ck_ad2_solve(a,warm,out);
        t[2]=now_ns();
        if (rc) goto done;
        for (size_t i=0;i<cfg->n*cfg->n;++i) out[i]=NAN;
        t[3]=now_ns();
    }
    if (basis && reduced)
        rc=ck_cheb_solve_observed(p,q,out,save_vector,basis);
    else
        rc=reduced ? ck_cheb_solve(p,q,out) : ck_ad2_solve(a,q,out);
    t[4]=now_ns();
    if (reduced) *report=ck_cheb_plan_info(p);
    else report->ad2=ck_ad2_plan_info(a);
    if (reduced) *detail=ck_cheb_plan_tracer_info(p,0);
    if (rows) {
        const struct cell_weights *w=(reduced?p->ad2:a)->weights;
        for (size_t i=0;i<cfg->n*cfg->n;++i) {
            rows[5*i]=w[i].center;
            rows[5*i+1]=w[i].east; rows[5*i+2]=w[i].west;
            rows[5*i+3]=w[i].north; rows[5*i+4]=w[i].south;
        }
    }
done:
    if (p) ck_cheb_plan_destroy(p);
    if (a) ck_ad2_plan_destroy(a);
    t[5]=now_ns();
    return rc;
}
