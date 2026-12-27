"""Test three endpoint transition laws directly against the ball operator.

All examples fix R, not lambda. Scalar logs use 65 digits to keep
small differences after multiplication by n. Kernel quadrature remains
double precision and is checked with two truncations and node counts.
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import mpmath as mp
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import eigh
from math import sqrt,ceil
from gaussian_renewal import check,log_M

def nodes(length,count):
    x,w=roots_legendre(count)
    return .5*length*(1+x),.5*length*w

def original(n,b_exact,r):
    b=float(b_exact)
    a=sqrt(n*b)
    h=a*b
    alpha=(n-1)/2
    def logweight(x,y):
        # One signed deficit, no subtraction of two moving logarithms.
        d=(a/n)*(x+y)
        v=(x-y)**2/n
        p=(1.-d)**2
        on=(d<1.-sqrt(b))&(v<1.)
        p=np.where(on,p,1)
        J=(b*d*(2-d)+v*(p-(2-b)*b))/((1-b)*(p-v*b))
        return np.where(on,alpha*np.log1p(-np.where(on,J,0.)),-np.inf)
    L=(10+2*r)*max(1.,h**(-1/3))/max(1.,h)
    if h>.2:
        L=(23+5*r)/h
    N=ceil((2.7+.35*r)*L)+46+10*r
    x,w=nodes(L,N)
    root=np.sqrt(w)
    K=root[:,None]*np.exp(logweight(x[:,None],x[None,:]))*root[None,:]
    lam,P=eigh(K,subset_by_index=[N-1,N-1],driver="evr")
    p=P[:,0]
    if p.sum()<0: p=-p
    check(p.min()>-1.e-9 and np.linalg.norm(K@p-lam[0]*p)<1.e-10*lam[0],"Perron residual")
    # Integrate the continued vector directly, in inward/outward
    # coordinates u=a*x. The common normalization cancels.
    u,wu=nodes(40+8*r,86+22*r)
    def edge(sign):
        f=logweight(sign*u[:,None]/a,x)
        f+=((alpha+1 if sign==1 else -alpha)*np.log1p(-2*sign*u/n))[:,None]
        return wu@(np.exp(f)@(root*p))
    logOI=mp.log(float(edge(-1)/edge(1)))
    volume=mp.sqrt(n)*mp.beta(mp.mpf('.5'),mp.mpf(n+1)/2)
    lt=mp.log(float(lam[0])/volume)
    rho=mp.mpf(n-1)/2*mp.log1p(-b_exact)+lt
    logc=rho+mp.mpf(n)/2*mp.log(4*b_exact)+logOI
    check(logc<0,"radius")
    L=-rho+mp.log1p(-mp.exp(logc))
    return L,logOI,N

def renewal(s):
    if s<32:
        return mp.mpf(log_M(float(s)))
    # Signed Taylor expansion after integrating against Gaussian
    # densities of all positive steps. The next omitted term is tiny.
    out=0
    factor=1/(mp.sqrt(2*mp.pi)*s)
    for j in range(11):
        out+=factor*mp.zeta(j+mp.mpf('1.5'))
        factor*=-(2*j+1)/(s*s)
    check(abs(factor)<mp.mpf('1e-20'),"moment tail")
    return out

def test(kind,j,u,r):
    # Implement three support scales. In the first, n*B^4 tends to
    # u^4. In the other two, L/n^(4/9) and L/sqrt(n) tend to u.
    if kind=="super":
        n=j**8
        b=u/j**2
    elif kind=="weak":
        n=j**9
        b=2*u/j**5
    else:
        n=j**12
        b=2*u/j**6
    L,loi,N=original(n,b,r)
    B=-mp.expm1(-2*L/n)
    if kind=="super":
        d=1-2*B
        logratio=n*mp.log(b/B)/2+loi+mp.log(d)-(1-B)/B*mp.log(
                   mp.sqrt(1-B)/(2*mp.sqrt(2*mp.pi*n)*B**mp.mpf('1.5')))
        return float(n*B**4),float(logratio),float(-1/(4*u**4)),N
    a0=mp.sqrt(2*L)
    logratio=n*mp.log(n*b/(2*L))/2+L/2+loi+energy*mp.root(n,3)-1-2*beta*a0+2*renewal(a0)
    change=2*energy*kappa*(2*L)**mp.mpf('1.5')/mp.root(n,3)**2
    if kind=="weak":
        return float(L/j**4),float(logratio),float(2*energy*kappa*(2*u)**mp.mpf('1.5')),N
    return float(L/j**6),float(logratio-change),float(-7*u**2/12),N

def main():
    global beta,energy,kappa
    mp.mp.dps=65
    energy=abs(mp.airyaizero(1))*mp.root(2,3)
    beta=-mp.zeta(mp.mpf('.5'))/mp.sqrt(2*mp.pi)
    kappa=-mp.zeta(mp.mpf('-.5'))/(3*mp.sqrt(2*mp.pi))
    print("track u j actual_scale log_ratio limiting_log delta nodes")
    maximum=0.
    count=0
    for key,steps in [("super",[4,16,64,256,1024]),("weak",[4,8,16,32]),("next",[4,8,16,32])]:
        for a in [".75","1","1.25"]:
            for j in steps:
                l0,r0,limit,_=test(key,j,mp.mpf(a),0)
                l1,r1,limit,N=test(key,j,mp.mpf(a),1)
                delta=r1-limit
                print("%-6s %4s %4d %.10f % .8f % .8f % .8f %4d"%(key,a,j,l1,r1,limit,delta,N))
                maximum=max(maximum,abs(r0-r1))
                count+=1
            check(abs(delta)<(.002 if key=="super" else .09),"last sample "+key+" "+a)
            check(r1*limit>0 and abs(r1)>.06,"log sign or omission "+key+" "+a)
    print("samples",count,"max quadrature difference %.3e"%maximum)
    check(maximum<.002,"cutoff sensitivity")
    print("PASS nine sequences, wrong signs and zero transitions rejected")

if __name__=="__main__":
    main()
