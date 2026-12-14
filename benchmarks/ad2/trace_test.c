/* Integration test only. Compile the measured harness with event hooks
 * inserted after its private definitions. Do not time this executable. */
#include <assert.h>
#include <stdio.h>

static char events[16];
static int used;
static const double *measured, *warm;

static uint64_t trace_clock(void)
{
    assert(used < 15);
    events[used++] = 'T';
    return now_ns();
}

static ck_ad2_status trace_solve(ck_ad2_plan *p, const double *q, double *out)
{
    assert(used < 15 && (q == measured || q == warm));
    events[used++] = q == measured ? 'M' : 'W';
    return ck_ad2_solve(p, q, out);
}

#define now_ns trace_clock
#define ck_ad2_solve trace_solve

int matched_solve(int,int,const ck_ad2_config *,const double *,const double *,
                  double *,ck_ad2_info *,uint64_t *);

int main(void)
{
    enum { n=16, b=5, elements=n*n*b };
    double q[elements], other[elements], out[elements], ref_out[elements];
    double e[n*n], v[n*n];
    for (size_t i=0; i<n*n; ++i) { e[i]=0.125; v[i]=-0.0625; }
    for (size_t i=0; i<elements; ++i) {
        q[i]=(double)(i%19)/19;
        other[i]=(double)(i%7)/7;
    }
    measured=q;
    warm=other;
    ck_ad2_config cfg={n,b,0.01,1,1e-11,e,v};
    ck_ad2_info info;
    uint64_t times[4];
    assert(compare_solve(0,&cfg,q,ref_out,&info)==0);
    for (int i=1; i<=6; ++i) {
        assert(compare_solve(i,&cfg,q,out,&info)==0);
        if (i!=LIMITED)
            for (size_t j=0;j<elements;++j) assert(fabs(out[j]-ref_out[j])<1e-13);
    }
    for (int method=0; method<=1; ++method) {
        for (int reuse=0; reuse<=1; ++reuse) {
            used=0;
            assert(matched_solve(method,reuse,&cfg,q,other,out,&info,times)==0);
            events[used]=0;
            assert(strcmp(events,reuse?"TTWTMTT":"TTMTT")==0);
            for (size_t j=0;j<elements;++j) assert(fabs(out[j]-ref_out[j])<1e-13);
        }
    }
    puts("Both builders used the correct input and timer order in both conditions.");
    return 0;
}
