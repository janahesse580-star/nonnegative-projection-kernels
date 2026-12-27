"""Check the moving-reference theorem without subtracting two near-one CDFs.

The inner quadrature integrates the spherical density between the reference
and the actual angular threshold. Results are diagnostic, not enclosures.
"""
import argparse
import math as M
import numpy as np
from scipy.integrate import quad
from scipy.special import betainc, gammaln, roots_legendre
from frontiers import bfactor, check, log_radii, shell


def params(m,k,u):
    theta=1-u*u/2
    b=-theta/(1+theta)
    if abs(b)<1.e-14:
        b=0.
    s=2*b
    log_mu=b*(M.log(2)+M.log1p(b)-M.log1p(2*b))-M.log1p(2*b)
    mu2=M.exp(2*log_mu)
    g=M.expm1(2*log_mu)/b if b else 2*(M.log(2)-2)
    tstar=-M.log1p(s)/s if s else -1.
    D=1/((1+s)*bfactor(m,k)) if k else M.exp(tstar)/(1+s)
    n=(m-1)/2
    log_delta=(M.log1p(-theta)-M.log(m)+gammaln(m/2)-gammaln(n)
               -.5*M.log(M.pi)+(n-1)*M.log1p(-theta**2))
    # log(P/delta).  The substitution t=y^2 controls the center singularity.
    if theta < -1.e-12:
        def rare(y):
            z=theta**2+(1-theta**2)*(-M.expm1(-y*y/n))
            return 2*y*M.exp(-y*y)/M.sqrt(z)
        rel=m*(1+theta)/(m-1)*quad(rare,0,11,epsabs=2e-12,epsrel=2e-12)[0]
        logpd=M.log(rel+g)
    else:
        F=.5+.5*np.sign(theta)*betainc(.5,n,theta**2)
        logpd=M.log(F+M.exp(log_delta)*g)-log_delta
    return theta,b,mu2,g,tstar,D,logpd


def difference(m,theta,b,n,shifts):
    # Compute (pi-F)/delta directly, using t=m(angle-theta)/(1-theta).
    logs,w=log_radii(b,n)
    S=logs[:,None]+logs[None,:]
    correction=2*m*np.sinh((logs[:,None]-logs[None,:])/(2*m))**2/(1-theta)
    nodes,weights=roots_legendre(n)
    out=[]
    for shift in shifts:
        upper=correction-m*np.expm1(-(S+2*shift)/m)
        integral=0.
        for x,weight in zip(nodes,weights):
            t=upper*(x+1)/2
            h=(1-theta)*t/m
            z=-h*(2*theta+h)/(1-theta**2)
            integrand=np.exp(((m-3)/2)*np.log1p(np.maximum(-1+1.e-15,z)))
            integral+=weight*integrand
        out.append(w @ (integral*upper/2) @ w)
    return np.array(out)


def test(m,k,rate,n):
    lam=M.sqrt(2)*M.exp(rate)
    u0=2/lam if rate<=0 else M.sqrt(4-lam*lam)
    th,b,mu2,g,tstar,D,logpd=params(m,k,u0)
    logC0=0. if rate<=0 else (m/2)*M.log1p(-th*th)
    L=(logC0+logpd-M.log(2*mu2*D))/(1+min(2*b,0))
    u1=u0*M.exp(-L/m)
    theta,b,mu2,g,tstar,D,logpd=params(m,k,u1)
    v,wt=shell(m,k,tstar,n)
    unnormalized=wt*np.exp(v)
    I=unnormalized.sum()
    C=M.exp(logC0-L)
    check(I>C,"positive lower bound required")
    response=difference(m,theta,b,n,v)
    observed=unnormalized @ (g-response)
    normal=2*mu2*D
    rhs=M.exp(logC0-L+logpd)
    # First two ratios should tend to one. Last is (P-K_witness^{-1})/delta.
    return np.array([observed/normal,rhs/normal,(observed-rhs)/(I-C)])


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--dims",type=int,nargs="+",default=[512,4096,32768,262144])
    parser.add_argument("--order",type=int,default=28)
    args=parser.parse_args()
    for m in args.dims:
        check(m>=512,"diagnostic requires m>=512")
        print(" m       k     log(lam/sqrt2)   response    pivot     inverse-resid   order-diff")
        for k in (0,m):
            shifts=[-.65/M.log(m),-.3/m**.25,-.5/M.sqrt(m),0.,
                    .5/M.sqrt(m),.3/m**.25,.65/M.log(m)]
            for a in shifts:
                x=test(m,k,a,args.order)
                y=test(m,k,a,args.order+8)
                diff=np.max(np.abs(x-y))
                check(np.isfinite(y).all() and diff<1e-5,"quadrature order check")
                print(f"{m:7d} {k:7d} {a:14.9f}   {y[0]:10.7f} {y[1]:10.7f}  {y[2]:12.7f}    {diff:.1e}")
