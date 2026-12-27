"""Deterministic floating checks of actual radial and horizontal witnesses.

This program measures constructive lower bounds for K, not finite-m optima.
Uses log-volume Gauss-Laguerre quadrature and an independent beta integral
with the small factor divided out. See docs/Verification.md.
"""
import argparse
from math import pi, sqrt, log, log1p, exp
import numpy as np
from scipy.special import roots_laguerre, roots_legendre, betainc, gammaln


def check(flag, description):
    if not flag:
        raise ValueError(description)


def bfactor(m,k):
    if not k:
        return 1.
    return exp(gammaln(1+k/2)+gammaln(1+m/2)-gammaln(1+(m+k)/2)
               +k/2*log1p(m/k)+m/2*log1p(k/m))


def shell(m,k,critical_point,order):
    if k==0:
        return np.array([critical_point]),np.array([1.])
    x,w=roots_legendre(order)
    # Integrate y=d-d0 in [-min(d0,42),0].
    limit=min(42,m*log1p(k/m)/2)
    y=(x-1)*(limit/2)
    logratio=-(1+2/m)*y+(k/2-1)*np.log1p(-(m/k)*np.expm1(-2*y/m))
    return y,w*(limit/2)*np.exp(logratio)/bfactor(m,k)


def log_radii(b,n):
    # Handle the two signs separately to absorb the singularity for b<0.
    t,wt=roots_laguerre(n)
    S=2*(1+b)/(1+2*b)
    if b<0:
        v=t/(1+b)
        weights=wt*np.expm1(b*v)/b
    elif b>0:
        v=t
        weights=wt*(-np.expm1(-b*v))*(1+b)/b
    else:
        v=t
        weights=wt*t
    check(abs(weights.sum()-1)<5e-12,"log-volume masses")
    return log(S)-v,weights


def cap_factor(x,m):
    """T_m(x)/(1-x^2)^((m-1)/2), positive x away from zero."""
    a=(m-1)/2
    nodes,weights=roots_laguerre(20)
    z=1-x*x
    total=0
    for y,w in zip(nodes,weights):
        total=total+w/np.sqrt(1-z*np.exp(-y/a))
    return total*exp(gammaln(a+.5)-gammaln(a)-.5*log(pi))/(2*a)


def cap_relative(x,x0,m):
    # Rare probabilities are stored relative to T_m(x0). Negative
    # thresholds only occur in exponentially negligible corner cells.
    ans=np.zeros_like(x)
    middle=(x>0.10)&(x<1)
    a=(m-1)/2
    X=x[middle]
    ratio=-(X-x0)*(X+x0)/(1-x0*x0)
    ans[middle]=np.exp(a*np.log1p(ratio))*cap_factor(X,m)/cap_factor(x0,m)
    if (x<=.10).any():
        low=x[x<=.10]
        tail=.5*betainc(a,.5,np.maximum(0,1-low*low))
        direct=np.where(low<0,1-tail,tail)
        ans[x<=.10]=direct*np.exp(-a*log1p(-x0*x0))/cap_factor(x0,m)
    return ans


def experiment(m,k,n,regime,t=0.):
    a=(m-1)/2
    B=bfactor(m,k)
    if regime=="sub":
        b=.5
        theta=-1/3
        power=2*b
        mu=(2*(b+1)/(2*b+1))**b/(2*b+1)
        D=power/((1+power)*B) if k else power*(1+power)**(-1-1/power)
        target=D**power/mu**2
        ell=-log(D)
        point=-log1p(power)/power
    elif regime=="crit":
        theta=-np.expm1(-2*t/sqrt(m))
        F=.5+.5*np.sign(theta)*betainc(.5,a,theta**2)
        delta=(1-theta)*exp(gammaln(m/2)-gammaln(a)-.5*log(pi)+(a-1)*log1p(-theta*theta))/m
        D=1/B if k else exp(-1)
        b=0
        ell=log(F/(2*delta*D))
        point=-1
        target=F+2*delta*(log(2)-2+ell)
    elif regime=="super":
        # U_*^2 = 4-lambda^2 = 4/3; theta=1/3, p=1/2.
        theta=1/3
        b=-theta/(1+theta)
        p=-2*b
        nu=(2*(1+b)/(1+2*b))**b/(1+2*b)
        A=nu**2/(theta*sqrt(2*pi*(1-theta**2)))
        G=sqrt(1-theta**2)
        D=p/((1-p)*B) if k else p*(1-p)**((1-p)/p)
        target=(A/sqrt(m))**(1/(1-p))*D**(p/(1-p))
        ell=-log(D*A/sqrt(m))/(1-p)
        point=log(1-p)/p
    else:
        raise ValueError("unknown regime")
    y,wh=shell(m,k,point,n)
    v=ell+y
    l,w=log_radii(b,n)
    lsum=l[:,None]+l[None,:]
    diff=(l[:,None]-l[None,:])/m
    # Accurate even when cosh(diff)-1 and theta are tiny.
    angle=theta+2*np.sinh(diff/2)**2
    result=[]
    for shift in v:
        z=angle-(1-theta)*np.expm1(-(lsum+2*shift)/m)
        if regime=="crit":
            cap=.5+.5*np.sign(z)*betainc(.5,a,np.minimum(1,z**2))
        elif regime=="sub":
            cap=cap_relative(-z,-theta,m)
        else:
            cap=cap_relative(z,theta,m)*cap_factor(theta,m)/G
        result.append(w @ cap @ w)
    mass=wh @ np.exp(v)
    scaled=wh @ (np.exp(v)*np.array(result))
    if regime=="sub":
        estimate=(mass-1)/scaled
    elif regime=="crit":
        estimate=scaled/(mass-1)
        # normalized remainder in the reciprocal expansion
        return (estimate-target)/(2*delta)
    else:
        # (K-1)/G^m; the subtracted term in the denominator is tiny.
        estimate=(scaled-1)/(mass-G**m*scaled)
    return estimate/target


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--dims",nargs="+",type=int,default=[512,2048,8192,32768])
    parser.add_argument("--order",type=int,default=40)
    args=parser.parse_args()
    print("Constructive bounds. Critical columns give signed normalized residuals.")
    print(" m      k    sub/target   crit(-.5)   crit(0)    crit(.5)   super/target  order-diff")
    for m in args.dims:
        check(m>=512,"use m>=512 in this diagnostic")
        for k in (0,m):
            def row(n):
                return np.array([experiment(m,k,n,"sub")]+
                         [experiment(m,k,n,"crit",t) for t in (-.5,0,.5)]+
                         [experiment(m,k,n,"super")])
            val=row(args.order)
            ref=row(args.order+12)
            err=np.max(np.abs(ref-val))
            check(np.all(np.isfinite(ref)),"finite results")
            print(f"{m:6} {k:6} "+' '.join(f"{x:11.7f}" for x in ref)+f"   {err:.2e}",flush=True)
