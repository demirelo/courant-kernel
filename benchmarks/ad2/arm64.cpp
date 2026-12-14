// Small Apple Silicon experiment. Both paths specialize for 32 tracers.
// No fused operations. Five products and four additions in CK order.
#include <cstddef>
using std::size_t;

static inline void neon8(double *out, const double *q, const double *e,
                         const double *w, const double *u, const double *s,
                         double a, double b, double c, double d, double f)
{
#define ADD_FACE(src, coeff) \
    "ldp q20, q21, [%[" #src "]]\n" \
    "ldp q22, q23, [%[" #src "], #32]\n" \
    "fmul v20.2d, v20.2d, %[y" #coeff "].d[0]\n" \
    "fmul v21.2d, v21.2d, %[y" #coeff "].d[0]\n" \
    "fmul v22.2d, v22.2d, %[y" #coeff "].d[0]\n" \
    "fmul v23.2d, v23.2d, %[y" #coeff "].d[0]\n" \
    "fadd v16.2d, v16.2d, v20.2d\n" \
    "fadd v17.2d, v17.2d, v21.2d\n" \
    "fadd v18.2d, v18.2d, v22.2d\n" \
    "fadd v19.2d, v19.2d, v23.2d\n"
    asm volatile(
        "ldp q16, q17, [%[q]]\n"
        "ldp q18, q19, [%[q], #32]\n"
        "fmul v16.2d, v16.2d, %[ya].d[0]\n"
        "fmul v17.2d, v17.2d, %[ya].d[0]\n"
        "fmul v18.2d, v18.2d, %[ya].d[0]\n"
        "fmul v19.2d, v19.2d, %[ya].d[0]\n"
        ADD_FACE(e,b) ADD_FACE(w,c) ADD_FACE(u,d) ADD_FACE(s,f)
        "stp q16, q17, [%[o]]\n"
        "stp q18, q19, [%[o], #32]\n"
        :
        : [o]"r"(out), [q]"r"(q), [e]"r"(e), [w]"r"(w), [u]"r"(u), [s]"r"(s),
          [ya]"w"(a), [yb]"w"(b), [yc]"w"(c), [yd]"w"(d), [yf]"w"(f)
        : "v16","v17","v18","v19","v20","v21","v22","v23","memory");
#undef ADD_FACE
}

template<bool hand>
static void step(size_t n, const double *__restrict co, const double *__restrict q,
                 double *__restrict out)
{
    for (size_t y=0; y<n; ++y) {
        const size_t up=(y+1==n?0:y+1)*n, down=(y?y-1:n-1)*n;
        for (size_t x=0; x<n; ++x) {
            const size_t i=y*n+x;
            const double *p=q+32*i, *e=q+32*(x+1==n?i+1-n:i+1);
            const double *w=q+32*(x?i-1:i+n-1), *u=q+32*(up+x), *s=q+32*(down+x);
            const double a=co[5*i], b=co[5*i+1], c=co[5*i+2], d=co[5*i+3], f=co[5*i+4];
            if constexpr (hand) {
                for (int k=0;k<32;k+=8)
                    neon8(out+32*i+k,p+k,e+k,w+k,u+k,s+k,a,b,c,d,f);
            } else {
                for (int k=0;k<32;++k)
                    out[32*i+k] = a*p[k]+b*e[k]+c*w[k]+d*u[k]+f*s[k];
            }
        }
    }
}

extern "C" void advance(int hand, size_t n, size_t steps, const double *co,
                        const double *initial, double *first, double *second)
{
    const double *q=initial;
    for (size_t t=0;t<steps;++t) {
        double *out=t%2?second:first;
        if (hand) step<true>(n,co,q,out);
        else step<false>(n,co,q,out);
        q=out;
    }
}
