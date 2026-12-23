/* Homogeneous Taylor sums for real matrix 0F1 in dimensions 2 and 3.
   Inputs x,y,z are the elementary invariants of T Y / alpha.
   See Section 2. No external library and no fast-math transformations. */
#include <R.h>
#include <Rinternals.h>
#include <float.h>
#include <math.h>
#define MAXD 96
#define BLOCK 128
#if defined(__SIZEOF_FLOAT128__) && defined(__GNUC__) && !defined(__clang__)
typedef __float128 wide;
#define WIDE_EPS 1.93e-34
#else
typedef long double wide;
#define WIDE_EPS LDBL_EPSILON
#endif

/* Rare cancellation. Recompute from the nonnegative monomials themselves.
   Work in scaled arguments throughout. */
static double retry(double x, double y, double z, double tau, double alpha,
                    int m, int D, double *J, double *E) {
    wide a=alpha, b=a-0.5, c=a-1, u[MAXD+1], v[MAXD+1], den[MAXD+1];
    wide s=0, t=0, mass=0;
    u[0]=v[0]=den[0]=1;
    for (int k=1;k<=D;++k) {
        u[k]=u[k-1]*x/k;
        v[k]=v[k-1]*y/k;
        den[k]=-den[k-1]*a/(a+k-1);
    }
    for (int k=0;k<=D;++k) {
        wide layer=den[k], term=0;
        for (int w=0;w<=(m==3?k/3:0);++w) {
            if(w) layer*=z*(k+2*a-3+w)/(w*(c+w-1)*(b+2*w-2)*(b+2*w-1));
            wide factor=layer;
            for (int i=0;2*i<=k-3*w;++i) {
                if(i) factor/=b+2*w+i-1;
                term+=factor*u[k-3*w-2*i]*v[i];
            }
        }
        s+=term;
        t+=k*term;
        mass+=(k+1)*(term<0?-term:term);
    }
    *J=(double)s;
    *E=(double)t;
    return (double)(mass*WIDE_EPS*(1+tau));
}

SEXP csda_bessel(SEXP X, SEXP Y, SEXP Z, SEXP T, SEXP A, SEXP M, SEXP K) {
    const int m=asInteger(M), D=asInteger(K);
    const double a=asReal(A);
    R_xlen_t n=XLENGTH(X);
    if ((m!=2 && m!=3) || !(a>m-0.5) || D<2 || D>MAXD ||
        XLENGTH(Y)!=n || XLENGTH(Z)!=n || XLENGTH(T)!=n ||
        TYPEOF(X)!=REALSXP || TYPEOF(Y)!=REALSXP || TYPEOF(Z)!=REALSXP ||
        TYPEOF(T)!=REALSXP || n>INT_MAX) Rf_error("Malformed series inputs");
    SEXP out=PROTECT(allocMatrix(REALSXP,(int)n,2));
    double *j=REAL(out), *e=j+n;
    const double *x=REAL(X), *y=REAL(Y), *z=REAL(Z), *tau=REAL(T);
    const int last=m==3?D/3:0;
    double coeff[MAXD/3+1][MAXD+1], p[MAXD/3+1][MAXD+1], q[MAXD/3+1][MAXD+1];
    double g=1, worst=0, retries=0;
    for (int k=0;k<=D;++k) {
        if (k) g*=-a/(a+k-1);
        double hcoef=g;
        for(int w=0;w<=(m==3?k/3:0);++w) {
            const double h=a-0.5+2*w;
            if(w) hcoef*=(k+2*a-3+w)/(w*(a-2+w)*(h-2)*(h-1));
            int r=k-3*w;
            coeff[w][r]=hcoef;
            if(r) {
                p[w][r]=(2*r+2*h-3)/(r*(r+2*h-2));
                q[w][r]=1/(r*(r+2*h-2));
            }
        }
    }
    for (R_xlen_t offset=0;offset<n;offset+=BLOCK) {
        if ((offset%65536)==0) R_CheckUserInterrupt();
        int count=n-offset<BLOCK?(int)(n-offset):BLOCK;
        double f[BLOCK], b[BLOCK], c[BLOCK], zpow[BLOCK], s[BLOCK], t[BLOCK], mass[BLOCK];
        for (int i=0;i<count;++i) {
            R_xlen_t k=offset+i;
            f[i]=4*y[k]-x[k]*x[k];
            zpow[i]=1;
            s[i]=t[i]=mass[i]=0;
        }
        for (int w=0;w<=last;++w) {
            for (int i=0;i<count;++i) {
                if(w) zpow[i]*=z[offset+i];
                b[i]=0;
                c[i]=zpow[i];
                double r0=coeff[w][0]*c[i];
                s[i]+=r0;
                t[i]+=3*w*r0;
                mass[i]+=(3*w+1)*fabs(r0);
            }
            for (int r=1;r<=D-3*w;++r) {
                const double u=p[w][r], v=q[w][r], scale=coeff[w][r];
                for(int i=0;i<count;++i) {
                    double a1=u*x[offset+i]*c[i]+v*f[i]*b[i];
                    b[i]=c[i];
                    c[i]=a1;
                    double inc=scale*a1;
                    s[i]+=inc;
                    t[i]+=(r+3*w)*inc;
                    mass[i]+=(r+3*w+1)*fabs(inc);
                }
            }
        }
        for(int i=0;i<count;++i) {
            R_xlen_t k=offset+i;
            j[k]=s[i];
            e[k]=t[i];
            double rel=DBL_EPSILON*(1+tau[k])*mass[i];
            if(!R_FINITE(rel) || rel>1e-8 || fabs(j[k])>1.00000001) {
                rel=retry(x[k],y[k],z[k],tau[k],a,m,D,j+k,e+k);
                ++retries;
            }
            if(!R_FINITE(j[k]+e[k]+rel) || fabs(j[k])>1.000001 || rel>1e-6)
                Rf_error("Series cancellation after extended-precision check");
            if(rel>worst) worst=rel;
        }
    }
    setAttrib(out,install("indicator"),ScalarReal(worst));
    setAttrib(out,install("retries"),ScalarReal(retries));
    UNPROTECT(1);
    return out;
}
