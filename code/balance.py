"""Compare the leading reference, a slope correction, and a balanced root."""
from math import sqrt, exp, log, log1p
from scipy.optimize import brentq
from moving import params, shell, difference, check
import numpy as np


def compare(m,k,rate,n=36):
    lam=sqrt(2)*exp(rate)
    ref=2/lam if rate<=0 else sqrt(4-lam**2)
    init=params(m,k,ref)
    theta,b,mu2,g,tstar,D,logpd=init
    logc=0. if rate<=0 else (m/2)*log1p(-theta*theta)
    def logbal(t):
        _,b,m2,g,tstar,D,lp=params(m,k,ref*exp(-t/m))
        return logc-t+lp-log(2*m2*D)
    r0=logbal(0)
    first=r0/(1+min(2*b,0))
    slope=1+2*b-2*mu2*exp(-logpd)
    check(slope>0,"positive slope")
    newton=r0/slope
    # Here the optional k=m replacement D=1/((1+s)B) is used consistently.
    root=brentq(logbal,-1,2*first+4,xtol=2e-13)
    residuals=[]
    for L in (first,newton,root):
        theta,b,mu2,g,tstar,D,logpd=params(m,k,ref*exp(-L/m))
        v,wt=shell(m,k,tstar,n)
        W=wt*np.exp(v)
        I=W.sum()
        z=difference(m,theta,b,n,v)
        obs=W @ (g-z)
        err=(obs-exp(logc-L+logpd))/(I-exp(logc-L))
        residuals.append(err)
    return first,newton,root,logbal(first),logbal(newton),logbal(root),*residuals


if __name__=="__main__":
    print("m k shift | leading slope root | log-balance errors | three inverse residuals in delta units")
    for m in (512,4096,32768,262144):
        for k in (0,m):
            for shift in (-.65/log(m),0.,.65/log(m)):
                vals=compare(m,k,shift)
                check(abs(vals[5])<1e-8,"balanced residual")
                print(f"{m:6d} {k:6d} {shift:+.6f} | "
                      +" ".join(f"{x:.5f}" for x in vals[:3])+" | "
                      +" ".join(f"{x:+.3e}" for x in vals[3:6])+" | "
                      +" ".join(f"{x:+.3e}" for x in vals[6:]),flush=True)
