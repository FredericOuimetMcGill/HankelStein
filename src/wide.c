/* Optional GMP fallback for a single real-matrix Bessel kernel and its
   Euler derivative. This path uses positive monomials within each degree
   and avoids the fast recurrence. No global GMP precision state is changed.
   Input x,y,z are the elementary invariants of TY/alpha, tau = tr(T).
   Return J, Euler, and an absolute floating-point error indicator. The
   caller reports the analytic Taylor remainder bound separately. */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Visibility.h>
#include <gmp.h>
#include <float.h>
#include <math.h>

#define WIDE_MAXD 1024
#define WIDE_MAXBITS 4096

enum { A, BHALF, X, Y, Z, J, E, MASS, DEN, NUM, TMP, TERM, FIXED };

typedef struct {
    double x, y, z, tau, alpha;
    int m, D, bits, count;
    mpf_t *v;
} wide_job;

static void release_wide(void *data) {
    wide_job *job = data;
    for (int i=0; i<job->count; ++i) mpf_clear(job->v[i]);
}

/* For k = u+2i+3w, each term in the homogeneous component is
 (-alpha)^k/(alpha)_k * (k+2alpha-2)_w * x^u y^i z^w /
 [u! i! w! (alpha-1)_w (alpha-1/2)_(i+2w)].
 Powers and rising factorials are updated by ratios. The only subtraction
 of terms with potentially comparable magnitudes is the alternating sum
 over k. In dimension two or for zero determinant we only need w=0. */
static SEXP sum_wide(void *data) {
    wide_job *job = data;
    const int D = job->D;
    const int last = job->m==3 && job->z>0 ? D/3 : 0;
    mpf_t *v=job->v, *xp=v+FIXED, *layer=xp+D+1, *yp=layer+D+1;
    mpf_ptr a=v[A], b=v[BHALF], x=v[X], y=v[Y], z=v[Z], j=v[J], e=v[E];
    mpf_ptr mass=v[MASS], den=v[DEN], num=v[NUM], tmp=v[TMP], term=v[TERM];
    mpf_set_d(a,job->alpha);
    mpf_set_d(b,.5);
    mpf_sub(b,a,b);
    mpf_set_d(x,job->x);
    mpf_set_d(y,job->y);
    mpf_set_d(z,job->z);
    mpf_set_ui(xp[0],1);
    mpf_set_ui(layer[0],1);
    mpf_set_ui(yp[0],1);
    for (int k=1; k<=D; ++k) {
        mpf_mul(xp[k],xp[k-1],x);
        mpf_div_ui(xp[k],xp[k],k);
        mpf_add_ui(den,a,k-1);
        mpf_mul(layer[k],layer[k-1],a);
        mpf_div(layer[k],layer[k],den);
    }
    for (int w=0; w<=last; ++w) {
        if ((w%4)==0) R_CheckUserInterrupt();
        if (w) {
            /* w (a+w-2) (b+2w-2) (b+2w-1) */
            mpf_add_ui(den,a,w);
            mpf_sub_ui(den,den,2);
            mpf_mul_ui(den,den,w);
            mpf_add_ui(tmp,b,2*w-2);
            mpf_mul(den,den,tmp);
            mpf_add_ui(tmp,tmp,1);
            mpf_mul(den,den,tmp);
            for (int k=3*w; k<=D; ++k) {
                mpf_mul_2exp(num,a,1);
                mpf_add_ui(num,num,k+w-3);
                mpf_mul(num,num,z);
                mpf_mul(layer[k],layer[k],num);
                mpf_div(layer[k],layer[k],den);
            }
        }
        if (job->y>0) {
            for (int i=1; i<=(D-3*w)/2; ++i) {
                mpf_add_ui(den,b,2*w+i-1);
                mpf_mul_ui(den,den,i);
                mpf_mul(yp[i],yp[i-1],y);
                mpf_div(yp[i],yp[i],den);
            }
        }
        for (int k=3*w; k<=D; ++k) {
            const int r=k-3*w;
            mpf_set(term,xp[r]);
            if (job->y>0) {
                for (int i=1; i<=r/2; ++i) {
                    mpf_mul(tmp,xp[r-2*i],yp[i]);
                    mpf_add(term,term,tmp);
                }
            }
            mpf_mul(term,term,layer[k]);
            mpf_mul_ui(tmp,term,k+1);
            mpf_add(mass,mass,tmp);
            if (k&1) mpf_neg(term,term);
            mpf_add(j,j,term);
            mpf_mul_ui(tmp,term,k);
            mpf_add(e,e,tmp);
        }
    }
    double Jd=mpf_get_d(j), Ed=mpf_get_d(e);
    /* Track total variation including differentiation, with a generous
       guard for accumulated GMP truncation. Also allow for conversion to
       binary64 and forming Euler + tau*J. This diagnostic is not a bound
       on errors in the input invariants. */
    long exponent=0;
    (void)mpf_get_d_2exp(&exponent,mass);
    double err=(1+job->tau)*ldexp(1.0,(int)exponent-job->bits+56) +
        4*DBL_EPSILON*((1+job->tau)*fabs(Jd)+fabs(Ed));
    if (!R_FINITE(Jd) || !R_FINITE(Ed) || !R_FINITE(err) ||
        fabs(Jd)>1.000001 || err>1e-9)
        Rf_error("GMP series failed its precision diagnostic");
    SEXP out=PROTECT(Rf_allocVector(REALSXP,3));
    REAL(out)[0]=Jd;
    REAL(out)[1]=Ed;
    REAL(out)[2]=err;
    UNPROTECT(1);
    return out;
}

SEXP attribute_visible csda_wide(SEXP arg) {
    if (TYPEOF(arg)!=REALSXP || XLENGTH(arg)!=7)
        Rf_error("Expected a double vector (x,y,z,tau,alpha,m,D)");
    const double *p=REAL(arg);
    for (int i=0;i<7;++i) if (!R_FINITE(p[i])) Rf_error("Nonfinite GMP input");
    if ((p[5]!=2 && p[5]!=3) || p[6]<2 || p[6]>WIDE_MAXD ||
        floor(p[6])!=p[6] || p[4]<=p[5]-.5 || p[0]<0 || p[1]<0 ||
        p[2]<0 || p[3]<0 || (p[5]==2 && p[2]!=0))
        Rf_error("Invalid GMP series inputs or unsupported degree");
    wide_job job = {p[0],p[1],p[2],p[3],p[4],(int)p[5],(int)p[6],0,0,NULL};
    /* For valid PSD arguments, Maclaurin's inequalities hold. Allow
       componentwise rounding at repeated eigenvalues. */
    if (job.y>(1+1e-9)*(job.m-1)/(2*job.m)*job.x*job.x ||
        job.z>(1+1e-9)/27*job.x*job.x*job.x)
        Rf_error("Inconsistent elementary invariants");
    /* The same balanced-partition majorant as in the R degree selector.
       Sum of absolute terms is at most (D+1) times the largest majorant.
       Budget 128 extra bits beyond that loss and the Euler/trace weight. */
    double logx=log(fmax(job.x,1e-300)), maxlog=0, logterm=0;
    for (int i=0;i<=job.D;++i) {
        logterm+=logx-log(i+1)-log1p((i/job.m-(i%job.m)/2.0)/job.alpha);
        if (i<job.D) maxlog=fmax(maxlog,logterm);
    }
    double weight=log(job.D+1+job.tau);
    if (!R_FINITE(logterm) || logterm+weight>log(1e-6))
        Rf_error("Insufficient GMP Taylor degree");
    double need=128+ceil((maxlog+weight+log(job.D+1))/log(2.0));
    if (!R_FINITE(need) || need>WIDE_MAXBITS)
        Rf_error("GMP precision budget exceeded");
    job.bits=need<192 ? 192 : (int)need;
    job.count=FIXED+2*(job.D+1)+job.D/2+1;
    job.v=(mpf_t *)R_alloc(job.count,sizeof(mpf_t));
    R_CheckUserInterrupt();
    for (int i=0;i<job.count;++i) mpf_init2(job.v[i],job.bits);
    return R_ExecWithCleanup(sum_wide,&job,release_wide,&job);
}
