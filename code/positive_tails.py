"""Positive beta recurrences for very fast approaches to the right endpoint.

This tests two exact scalar formulas and their asymptotics. It does not
replace the analytic comparison of arbitrary spatial fields. The n**2
track includes parameters far below the binary64 underflow threshold.
"""
from math import isfinite
import mpmath as mp
from scipy.special import betainc
from gaussian_renewal import check

def compute(n,k,kind):
    check(k%2==0,"even horizontal dimension")
    m=k//2
    v=mp.mpf(n)/2
    nu=mp.mpf(n)*k/(n+k)
    D={"bulk":mp.log(n),"early":v/4,"low":v*(mp.log(nu)-mp.mpf('.5')),
       "edge":v*mp.log(nu),"late":v*(mp.log(nu)+mp.mpf('.5')),
       "deep":mp.mpf(n)**2}[kind]
    B=mp.exp(-D)
    alpha=B/(1-B)
    y0=v*mp.log1p(mp.mpf(k)/n)
    A=v+1
    logA=mp.loggamma(A)+mp.loggamma(m+1)-mp.loggamma(A+m)
    logQinf=-y0-logA
    def s(x):
        return (mp.mpf(n)/(n+k))*mp.exp(-x/v)
    def logQ(x):
        return logQinf+m*mp.log1p(-s(x))
    def Hrel(x):
        return logQ(x)+D-x
    lo=mp.mpf(0)
    hi=D+logQinf+1
    check(Hrel(lo)>0 and Hrel(hi)<0,"right root bracket")
    for j in range(190):
        mid=(lo+hi)/2
        if Hrel(mid)>0:
            lo=mid
        else:
            hi=mid
    t=(lo+hi)/2
    def tail(x,c):
        frac=s(x)/(1-s(x))
        a=v*(1-c)
        term=m*frac/(a+1)
        value=term
        for j in range(1,m):
            ratio=(m-j)*frac/(a+1+j)
            term*=ratio
            value+=term
            if ratio<1 and term<(1-ratio)*mp.mpf('1e-48'):
                break
        return value
    if v*alpha<mp.mpf('1e-23'):
        g=v*(mp.digamma(A+m)-mp.digamma(A))-y0
        g+=alpha*v*v/2*(mp.polygamma(1,A)-mp.polygamma(1,A+m))
    else:
        c=v*alpha
        g=(mp.loggamma(A-c)-mp.loggamma(A)
           +mp.loggamma(A+m)-mp.loggamma(A+m-c))/alpha-y0
    tau0=tail(t,0)
    def stationary(z):
        return Hrel(z)-mp.log1p(alpha)-alpha*(g-z)+mp.log1p(alpha*tail(z,alpha))
    if abs(stationary(t))<mp.mpf('1e-39'):
        z=t
    else:
        z=mp.findroot(stationary,(t,t+1),tol=mp.mpf('1e-37'),verify=False)
    check(abs(stationary(z))<mp.mpf('1e-35') and z>=t-mp.mpf('1e-32'),
          "truncated beta saddle")
    ell=logQ(z)-g+mp.log1p(alpha*tail(z,alpha))/alpha
    diff=ell-(logQ(t)+tau0+nu/(2*n)+B*nu/4)
    extra=logQinf-ell+nu/(2*n)
    theta=mp.exp((logA-D)/v)
    target=-m*mp.log1p(-theta)
    if kind=="bulk":
        regular=betainc(n/2+1,k/2,float(s(t)))
        check(abs(float(tau0)*float(B)-regular)<2.e-7,"regular beta mismatch")
    check(isfinite(float(ell)) and ell>0,"pressure sign")
    # The logs need not be equivalent in the bulk or early range.
    # A shift below the root tolerance is returned as zero.
    # Keep the original multiscale columns out of binary64 during printing.
    return D,nu*B,tau0,ell,diff,extra,target,z-t

def main():
    mp.mp.dps=70
    print("n k path D nuB tail/B log_cost U4_residual horizontal_log Nash_log_proxy mode_minus_cutoff")
    count=0
    for n in (2**10,2**14,2**18):
        for k in (2,2*int(n**.5),n,n*n):
            for tag in ("bulk","early","low","edge","late","deep"):
                q=compute(n,k,tag)
                D,b,tail,ell,err,nash,target,shift=q
                print("%6d %11d %5s"%(n,k,tag),
                      " ".join(mp.nstr(v,8,max_fixed=6,min_fixed=-3) for v in q))
                count+=1
                if n==2**18:
                    check(abs(err)<(.12 if tag=="bulk" else .0001),"U4 terminal")
                    if tag in ("low","edge","late","deep"):
                        check(abs(nash-target)<.001,"Nash transition")
                    if k==n and tag=="edge":
                        check(abs(nash-.25)<.001 and abs(nash-.5)>.21,
                              "missed dimension factor")
                    if k>=n and tag=="bulk":
                        check(abs(err+b/4)>.08,"quarter correction escaped")
                        check(shift>mp.mpf(".15"),"unjustified cutoff replacement")
    print("PASS",count,"positive recurrences, shifted cutoffs, Nash transition")

if __name__=="__main__":
    main()
