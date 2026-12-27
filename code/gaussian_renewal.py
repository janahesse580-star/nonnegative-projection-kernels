"""Independent Gaussian renewal and half-line Airy diagnostics.

The finite systems solve an integral equation with an unknown affine
continuation. No extrapolation constant or limiting slope is supplied.
Power series, a Fourier integral and the two direct Laplace integrals
are compared. All printed checks are floating point diagnostics.
"""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
from math import exp,expm1,fsum,log,pi,sqrt
import numpy as np
from scipy.linalg import solve,eigh
from scipy.integrate import quad
from scipy.special import ndtr,roots_legendre,zeta,erfcx,ai_zeros

def check(value,msg):
    if not value:
        raise ArithmeticError(msg)

phi0=1/sqrt(2*pi)
beta=-zeta(.5)*phi0
C=2**(1/3)*abs(ai_zeros(1)[0][0])
def phi(x):
    return phi0*np.exp(-.5*x*x)

def gauss(L,N):
    u,w=roots_legendre(N)
    return L*(u+1)/2,L*w/2

def log_M(s):
    """Fourier representation with the origin logarithm subtracted."""
    def integrand(t):
        x=.5*t*t
        # log((1-exp(-x))/x) = -x/2+x^2/24+O(x^4).
        r=(-.5*x+x*x/24) if x<1.e-4 else log(-expm1(-x)/x)
        return r/(s*s+t*t)
    ans,err=quad(integrand,0.,np.inf,epsabs=5.e-14,epsrel=2.e-13,limit=250)
    check(err*abs(s)<4.e-10,"Fourier quadrature warning")
    return log(sqrt(2)/s)-s*ans/pi

def from_series(s):
    # Expand exp(-x^2/(2*j)) under the density integral only for
    # s^2*j >= 120. The first unused term bounds the tail remainder
    # in exact arithmetic, by the signed Taylor bound.
    stop=max(2,int(np.ceil(120/s**2)))
    j=np.arange(1,stop,dtype=float)
    terms=list(.5*erfcx(s*np.sqrt(.5*j))/j)
    coef=phi0/s
    for k in range(14):
        add=coef*zeta(k+1.5,stop)
        if k<13:
            terms.append(add)
        else:
            check(abs(add)<8.e-13,"series tail")
        coef*=-(2*k+1)/s**2
    return fsum(terms)

def fit(L,N):
    # u(x)=integral_0^L phi(x-y)u(y)dy
    #       + (A x+B)Phi(x-L)+A phi(L-x).
    # Impose u(0)=1 and u(L)=A L+B, solving for both A and B.
    x,w=gauss(L,N)
    def cont(z):
        c=ndtr(z-L)
        return np.stack([z*c+phi(z-L),c],axis=-1)
    Q=phi(x[:,None]-x[None,:])*w
    F=solve(np.eye(N)-Q,cont(x))
    def basis(z):
        return (phi(z[...,None]-x)*w)@F+cont(z)
    bd=basis(np.array([0.,L]))
    bd[1]-=[L,1.]
    A,B=solve(bd,np.array([1.,0.]))
    ux=F@np.array([A,B])
    check(np.min(ux)>0 and np.min(np.diff(ux))>0,"bad half-line profile")
    r,w_r=gauss(12.,100)
    um=basis(-r)@np.array([A,B])
    def moments(s):
        I=w@(np.exp(-s*x)*ux)+exp(-s*L)*((A*L+B)/s+A/s**2)
        O=w_r@(np.exp(-s*r)*um)
        return I,O
    return A,B/A,moments

def top(H,precision):
    # Two different cutoffs and quadrature orders. The kernel is
    # represented as a symmetric weighted matrix on the half-line.
    q=H**(1/3)
    L=(9.0 if precision==0 else 10.0)/q
    if H>=.125: L=(15.0 if precision==0 else 18.0)/H
    L=min(L,(15. if precision==0 else 18.)/q)
    N=int(np.ceil((2.7 if precision==0 else 3.05)*L))+(34 if precision==0 else 46)
    x,w=gauss(L,N)
    weight=np.sqrt(w)*np.exp(-H*x)
    T=phi(x[:,None]-x[None,:])*weight[:,None]*weight[None,:]
    lam,v=eigh(T,subset_by_index=[N-1,N-1],driver="evr")
    u=v[:,0]
    t=lam[0]
    check(np.linalg.norm(T@u-t*u)<1.e-11*t,"eigenvector residual")
    return t,N

def main():
    print("Gaussian half-line | independent affine continuation")
    print("theoretical slope, intercept ratio, Airy energy: %.12f %.12f %.12f"%(sqrt(2),beta,C))
    for L,N in [(8.,54),(12.,82),(16.,112)]:
        A,B,f=fit(L,N)
        print("L=%2d N=%3d  %.11f  %.11f"%(L,N,A,B))
    check(abs(A-sqrt(2))<2.e-9 and abs(B-beta)<2.e-9,"affine continuation")
    print("s logM_fourier logM_series M_from_inside M_from_outside ratio")
    for s in [.0625,.125,.25,.5,1.,2.,4.,8.,16.]:
        x,y=log_M(s),from_series(s)
        I,O=f(s)
        print("%7.4f  %.11f  %.11f  %.10f  %.10f  %.10f"%(s,x,y,I*s,1/(O*s),O/I))
        check(abs(x-y)<5.e-12,"series/integral")
        check(max(abs(log(I*s)-x),abs(log(O*s)+x))<3.e-9,"half-line transform")
        check(abs(log(O/I)+2*x)<3.e-9,"ratio")
    check(abs(log(O/I)-2*x)>.03,"inverse-ratio mutation escaped")
    print("H^(1/3) t(H) fitted_beta N1 N2")
    for q in [.20,.10,.05,.025,.0125]:
        h=q**3
        t1,n1=top(h,0)
        t2,n2=top(h,1)
        fit_beta=(log(t2)+C*q**2)/(2*h)
        print("%.4f  %.12f  %.8f  %d %d"%(q,t2,fit_beta,n1,n2))
        check(abs(t1-t2)<2.e-10,"small H grid disagreement")
    check(abs(fit_beta-beta)<.002,"Airy boundary correction")
    check(abs(fit_beta)>.55 and abs(fit_beta+beta)>1.,"missing/reversed boundary correction not detected")
    print("H t(H) t(H)*2*sqrt(2*pi)*H")
    for h in [1.,2.,4.,16.,64.,256.]:
        t1,_=top(h,0)
        t2,_=top(h,1)
        rat=2*h*t2/phi0
        print("%6.1f  %.12f  %.11f"%(h,t2,rat))
        check(abs(t1/t2-1)<5.e-11,"large H grid disagreement")
    check(0.<1.-rat<1.e-5,"corner limit")
    print("PASS transforms, Gaussian tilt, reversed and omitted terms detected")
if __name__=="__main__":
    main()
