#include "../ad2/matched.c"
#define CK_KRYLOV_AD2_INCLUDED
#include "../../solver/ck_krylov.c"

/* The same binary and full grid for each coefficient source. */
int project(int source, int reduced, int reuse, const ck_ad2_config *cfg,
            const ck_krylov_options *opts, const double *q, const double *warm,
            double *out, ck_krylov_info *report, uint64_t *t, double *rows)
{
    if (!cfg || !opts || !q || !warm || !out || !report || !t ||
        cfg->batch!=1 || (unsigned)source>1 || (unsigned)reduced>1 ||
        (unsigned)reuse>1) return CK_AD2_INVALID;
    ck_krylov_plan *p=NULL;
    ck_ad2_plan *a=NULL;
    weight_builder builder=source ? upstream_weights : centered_weights;
    *report=(ck_krylov_info){0};
    t[0]=now_ns();
    int rc=reduced ? ck_krylov_create_with_builder(cfg,opts,builder,&p)
                   : create_plan(cfg,&a,builder);
    if (rc) return rc;
    t[1]=t[2]=t[3]=now_ns();
    if (reuse) {
        rc=reduced ? ck_krylov_solve(p,warm,out) : ck_ad2_solve(a,warm,out);
        t[2]=now_ns();
        if (rc) goto done;
        for (size_t i=0;i<cfg->n*cfg->n;++i) out[i]=NAN;
        t[3]=now_ns();
    }
    rc=reduced ? ck_krylov_solve(p,q,out) : ck_ad2_solve(a,q,out);
    t[4]=now_ns();
    if (reduced) *report=ck_krylov_plan_info(p);
    else report->ad2=ck_ad2_plan_info(a);
    if (rows) {
        const struct cell_weights *w=(reduced?p->ad2:a)->weights;
        for (size_t i=0;i<cfg->n*cfg->n;++i) {
            rows[5*i]=w[i].center;
            rows[5*i+1]=w[i].east; rows[5*i+2]=w[i].west;
            rows[5*i+3]=w[i].north; rows[5*i+4]=w[i].south;
        }
    }
done:
    if (p) ck_krylov_plan_destroy(p);
    if (a) ck_ad2_plan_destroy(a);
    t[5]=now_ns();
    return rc;
}
