/* Local experiment only. The upstream file contains no time driver.
 * Build against the independently downloaded, digest-checked file. */
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define main lanyon_empty_main
#include "advection_diffusion_iso_2d.c"
#undef main

#define AD(symbol) advection_diffusion_iso_2d_##symbol
typedef AD(coordinates) Point;
typedef AD(parameters) Params;
typedef AD(state) State;
typedef struct { double c, e, w, n, s; } Weights;
enum { DIRECT=1, HAND_FLUX, HAND_WEIGHTS, LANYON_WEIGHTS, LIMITED, MULTIPLY };

/* A face is oriented from l to r. Normal coordinates are locally unwrapped
 * even at the periodic seam. Tangential stencils have their true widths.
 * All velocities and diffusivities enter via P, never via coordinates. */
static inline __attribute__((always_inline)) double component(int y, double a, double D, double h,
                               double l, double r, double lm, double lp,
                               double rm, double rp, int limited, double ll, double rr)
{
    Point L={0,0}, R={y?0:h,y?h:0}, t={y?h:0,y?0:h};
    Point lm0={-t.x,-t.y}, lp0=t, rm0={R.x-t.x,R.y-t.y}, rp0={R.x+t.x,R.y+t.y};
    State left={l}, right={r}, slm={lm}, slp={lp}, srm={rm}, srp={rp};
    Params P={y?0:a,y?a:0,D};
    AD(centered_diffusion_interface_state) avg;
    AD(centered_diffusion_interface_gradient) grad;
    AD(diffusive_flux) diff;
    AD(flux) adv;
    if (!y) {
        AD(centered_diffusion_x_interface_state)(&L,&R,&left,&right,&P,&avg);
        AD(centered_diffusion_x_interface_gradient)(&L,&R,&left,&right,
            &lm0,&lp0,&rm0,&rp0,&slm,&slp,&srm,&srp,&P,&grad);
    } else {
        AD(centered_diffusion_y_interface_state)(&L,&R,&left,&right,&P,&avg);
        AD(centered_diffusion_y_interface_gradient)(&lm0,&lp0,&rm0,&rp0,
            &slm,&slp,&srm,&srp,&L,&R,&left,&right,&P,&grad);
    }
    State u={avg.interface_f};
    AD(gradient) g={grad.interface_f_x,grad.interface_f_y};
    if (y) AD(y_diffusive_flux)(&L,&P,&u,&g,&diff);
    else AD(x_diffusive_flux)(&L,&P,&u,&g,&diff);
    if (limited) {
        if (a==0) return -diff.diffusive_flux_f; /* avoid 0/|a| */
        Point b={-R.x,-R.y}, f={2*R.x,2*R.y};
        State back={ll}, forward={rr};
        AD(minmod_reconstruction) ul,ur;
        AD(lax_friedrichs_fluctuation) minus;
        if (y) {
            AD(minmod_y_right_reconstruction)(&b,&L,&R,&back,&left,&right,&P,&ul);
            AD(minmod_y_left_reconstruction)(&L,&R,&f,&left,&right,&forward,&P,&ur);
        } else {
            AD(minmod_x_right_reconstruction)(&b,&L,&R,&back,&left,&right,&P,&ul);
            AD(minmod_x_left_reconstruction)(&L,&R,&f,&left,&right,&forward,&P,&ur);
        }
        State uL={ul.reconstruction_f},uR={ur.reconstruction_f};
        if (y) {
            AD(y_flux)(&L,&P,&uL,&adv);
            AD(lax_friedrichs_y_left_fluctuation)(&L,&R,&uL,&uR,&P,&minus);
        } else {
            AD(x_flux)(&L,&P,&uL,&adv);
            AD(lax_friedrichs_x_left_fluctuation)(&L,&R,&uL,&uR,&P,&minus);
        }
        return adv.flux_f + minus.fluctuation_f - diff.diffusive_flux_f;
    }
    if (y) AD(y_flux)(&L,&P,&u,&adv);
    else AD(x_flux)(&L,&P,&u,&adv);
    return adv.flux_f - diff.diffusive_flux_f;
}

/* Common direct stencil. The compiler can eliminate the unused transverse
 * gradients for isotropic diffusion. Each oriented face is evaluated once. */
static inline __attribute__((always_inline)) void face(int mode,int y,size_t n,size_t b,size_t x,size_t row,const double *restrict q,
                        double a,double D,double h,double *restrict result)
{
    const size_t i=row*n+x;
    const size_t w=x?i-1:i+n-1, e=x+1<n?i+1:i+1-n;
    const size_t s=row?i-n:i+n*(n-1), u=row+1<n?i+n:x;
    const size_t r=y?u:e, lm=y?w:s, lp=y?e:u;
    const size_t rm=y?u-x+w%n:s-x+e%n, rp=u-x+e%n;
    const size_t ll=y?s:w, rr=y?(u+n)%(n*n):i-x+(x+2)%n;
    for (size_t k=0; k<b; ++k) {
        double l=q[i*b+k], z=q[r*b+k];
        if (mode==HAND_FLUX) result[k]=a*(0.5*(l+z))-D*((z-l)/h);
        else if (mode==MULTIPLY) result[k]=a*(0.5*(l+z))-(D*n)*(z-l);
        else result[k]=component(y,a,D,h,l,z,q[lm*b+k],q[lp*b+k],q[rm*b+k],
                                 q[rp*b+k],mode==LIMITED,q[ll*b+k],q[rr*b+k]);
    }
}

static inline __attribute__((always_inline)) void flux_step(int mode,size_t n,size_t b,double D,double dt,
        const double *east,const double *north,const double *restrict q,
        double *restrict out,double *restrict tmp)
{
    const double h=1.0/n;
    const size_t len=n*b;
    double *wrap=tmp, *below=tmp+len, *above=tmp+2*len, *right=tmp+3*len;
    for(size_t x=0;x<n;++x) {
        size_t i=n*(n-1)+x;
        face(mode,1,n,b,x,n-1,q,north[i],D,h,wrap+x*b);
    }
    for(size_t j=0;j<n;++j) {
        for(size_t x=0;x<n;++x) {
            size_t i=j*n+x;
            face(mode,0,n,b,x,j,q,east[i],D,h,right+x*b);
            if(j+1<n) face(mode,1,n,b,x,j,q,north[i],D,h,above+x*b);
        }
        const double *up=j+1<n?above:wrap, *down=j?below:wrap;
        for(size_t k=0;k<b;++k)
            out[j*len+k]=q[j*len+k]-(dt*n)*((right[k]-right[len-b+k])+(up[k]-down[k]));
        for(size_t k=b;k<len;++k)
            out[j*len+k]=q[j*len+k]-(dt*n)*((right[k]-right[k-b])+(up[k]-down[k]));
        double *swap=below; below=above; above=swap;
    }
}

static inline __attribute__((always_inline)) double basis(int y,double a,double D,double h,double l,double r)
{
    return component(y,a,D,h,l,r,0,0,0,0,0,0,0);
}

static void gather(size_t n,size_t b,const Weights *p,const double *restrict q,
                   double *restrict out)
{
    for(size_t y=0;y<n;++y) {
        size_t u=(y+1==n?0:y+1)*n, s=(y?y-1:n-1)*n;
        for(size_t x=0;x<n;++x) {
            size_t i=y*n+x, w=x?i-1:i+n-1, e=x+1<n?i+1:i+1-n;
            Weights a=p[i];
            for(size_t k=0;k<b;++k)
                out[i*b+k]=a.c*q[i*b+k]+a.e*q[e*b+k]+a.w*q[w*b+k]
                            +a.n*q[(u+x)*b+k]+a.s*q[(s+x)*b+k];
        }
    }
}

#include "ck_ad2.h"

/* The driver handles validated arrays in the same layout for all paths.
 * The adapter implements the same face checks as CK on the measured domain. */
int compare_solve(int mode,const ck_ad2_config *cfg,const double *initial,double *out,
                  ck_ad2_info *info)
{
    if (!cfg || !initial || !out || !info || !cfg->east || !cfg->north ||
        !isfinite(cfg->divergence_tol) || cfg->divergence_tol<0) return 1;
    if (mode==0) {
        ck_ad2_plan *plan=NULL;
        int code=ck_ad2_plan_create(cfg,&plan);
        if (code) return code;
        *info=ck_ad2_plan_info(plan);
        code=ck_ad2_solve(plan,initial,out);
        ck_ad2_plan_destroy(plan);
        return code;
    }
    const size_t n=cfg->n,b=cfg->batch;
    const double D=cfg->diffusivity,T=cfg->final_time,h=1.0/n;
    if(n<3 || n>65536 || !b || b>65536 || !(D>0) || !(T>0) ||
       !isfinite(D) || !isfinite(T) || mode<1 || mode>MULTIPLY) return 1;
    const size_t cells=n*n, count=cells*b;
    const double *e=cfg->east,*v=cfg->north;
    double steps=fmax(1,ceil(4*D*T*n*n/0.9));
    if(!isfinite(steps) || steps>=(double)SIZE_MAX) return 1;
    double dt=T/steps, scale=dt*n, mu=(D*n)*n*dt, speed=0, div=0;
    if (!isfinite(dt) || dt<=0 || !isfinite(scale) || !isfinite(mu) || mu<=0) return 1;
    const int weighted=(mode==HAND_WEIGHTS || mode==LANYON_WEIGHTS);
    Weights *coef=weighted?malloc(cells*sizeof(*coef)):NULL;
    double *flux=weighted?NULL:malloc(4*n*b*sizeof(double));
    double *q=malloc(count*sizeof(double)), *second=malloc(count*sizeof(double)), *next=second;
    int result=1;
    if(!q || !next || (weighted?!coef:!flux)) goto cleanup;
    for(size_t i=0;i<cells;++i) {
        if(!isfinite(e[i]) || !isfinite(v[i])) goto cleanup;
        speed=fmax(speed,fmax(fabs(e[i]),fabs(v[i])));
    }
    if(!isfinite(2*D*n) || speed>2*D*n) goto cleanup;
    /* The separate minmod test requires an extra advective restriction.
     * At most 1.5 times each upwind cell value reaches an outgoing face.
     * Allow for four outgoing faces. No TVD or error guarantee is claimed. */
    if (mode==LIMITED) {
        steps=fmax(1,ceil((4*D*n*n+6*speed*n)*T/0.9));
        if(!isfinite(steps) || steps>=(double)SIZE_MAX) goto cleanup;
        dt=T/steps;
        scale=dt*n;
        if(!isfinite(dt) || dt<=0 || !isfinite(scale)) goto cleanup;
    }
    for(size_t i=0;i<cells;++i) {
        size_t w=i%n?i-1:i+n-1, s=i>=n?i-n:i+cells-n;
        double d=n*((e[i]-e[w])+(v[i]-v[s]));
        double local=fmax(fmax(fabs(e[i]),fabs(e[w])),fmax(fabs(v[i]),fabs(v[s])));
        double tolerance=fmin(cfg->divergence_tol,64*DBL_EPSILON*n*local);
        if(!isfinite(d) || fabs(d)>tolerance) goto cleanup;
        div=fmax(div,fabs(d));
        if(!weighted && mode!=LIMITED && 1-4*mu-0.5*dt*d < 0) goto cleanup;
        if(mode==HAND_WEIGHTS) {
            double E=.5*e[i]*n*dt,W=.5*e[w]*n*dt,U=.5*v[i]*n*dt,S=.5*v[s]*n*dt;
            coef[i]=(Weights){1-4*mu-((E-W)+(U-S)),mu-E,mu+W,mu-U,mu+S};
        } else if(mode==LANYON_WEIGHTS) {
            /* Recover each independent coefficient from the linear face map. */
            double dc=basis(0,e[i],D,h,1,0)-basis(0,e[w],D,h,0,1)
                      +basis(1,v[i],D,h,1,0)-basis(1,v[s],D,h,0,1);
            coef[i]=(Weights){1-scale*dc, -scale*basis(0,e[i],D,h,0,1),
                scale*basis(0,e[w],D,h,1,0), -scale*basis(1,v[i],D,h,0,1),
                scale*basis(1,v[s],D,h,1,0)};
        }
        if(weighted) {
            Weights a=coef[i];
            if(!isfinite(a.c) || !isfinite(a.e) || !isfinite(a.w) ||
               !isfinite(a.n) || !isfinite(a.s) ||
               a.c<0 || a.e<0 || a.w<0 || a.n<0 || a.s<0) goto cleanup;
        }
    }
    *info=(ck_ad2_info){(size_t)steps,dt,speed/(D*n),div};
    for(size_t i=0;i<count;++i) if(!isfinite(initial[i])) goto cleanup;
    const double *current=initial;
    for(size_t j=0;j<info->steps;++j) {
        if(weighted) gather(n,b,coef,current,next);
        else if(mode==DIRECT) flux_step(DIRECT,n,b,D,dt,e,v,current,next,flux);
        else if(mode==HAND_FLUX) flux_step(HAND_FLUX,n,b,D,dt,e,v,current,next,flux);
        else if(mode==MULTIPLY) flux_step(MULTIPLY,n,b,D,dt,e,v,current,next,flux);
        else flux_step(LIMITED,n,b,D,dt,e,v,current,next,flux);
        current=next; next=next==q?second:q;
    }
    for(size_t i=0;i<count;++i) if(!isfinite(current[i])) goto cleanup;
    memcpy(out,current,count*sizeof(double));
    result=0;
cleanup:
    free(coef);free(flux);free(q);free(second);
    return result;
}
