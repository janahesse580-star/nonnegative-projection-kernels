"""Original finite ball operator versus the uniform excess and Airy laws.

Two quadratures are used on the physical ball. Inputs are support radii
and dimensions. The scalar parameter lambda and the cost come from the
finite ball only. The right-hand side uses independent Gaussian quadrature.
The two-sided convergence checks here are diagnostics, not interval proofs.
"""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
from math import exp,expm1,log,log1p,sqrt,pi,ceil
import numpy as np
from scipy.special import ndtr,erfcx,roots_legendre
from scipy.linalg import eigh
import mpmath as mp
from gaussian_renewal import beta,C,top,log_M,check

def quadr(L,N):
    x,w=roots_legendre(N)
    return L*(x+1.)/2,w*L/2

def physical_ball(n,b,refine):
    # R=1/sqrt(b), r=R-2x/sqrt(n). b here is the ACTUAL radius
    # parameter, not the leading approximation from lambda.
    a=sqrt(n*b)
    alpha=(n-1)/2
    h=a*b
    gamma=(1-1/n)*h/(1-b)
    cap=n/(2*a)
    with mp.workdps(48):
        norm=float(1/(mp.sqrt(n)*mp.beta(mp.mpf('.5'),mp.mpf(n+1)/2)))
    def angle(x,y):
        # Calculate log[(1-q^2)(p^2-1)/(p^2-q^2)]-log(1-b)
        # before raising to the angular power. Use a common shift
        # for the ratio p/R to retain small changes at large R.
        d=(x+y)*(a/n)
        v=(x-y)**2/n
        ok=(v<1.)&((1-d)>sqrt(b))
        d=np.where(ok,d,0.)
        v=np.where(ok,v,0.)
        den=(1-d)**2
        # (1-b/den)/(1-b)=1-b*d*(2-d)/((1-b)*den).
        value=np.log1p(-v)+np.log1p(-b*d*(2-d)/((1-b)*den))-np.log1p(-v*b/den)
        return np.where(ok,alpha*value,-np.inf)
    width=max(1.,gamma**(-1/3))/max(1.,gamma)
    limit=min(cap,(10. if refine==0 else 11.)*width)
    if gamma>.08:
        limit=min(cap,limit,(20. if refine==0 else 25.)/gamma)
    if gamma>=.5:
        limit=min(cap,(20. if refine==0 else 25.)/gamma)
    N=ceil((2.8 if refine==0 else 3.05)*limit)+(38 if refine==0 else 52)
    x,w=quadr(limit,N)
    sw=np.sqrt(w)
    matrix=norm*np.exp(angle(x[:,None],x[None,:]))*sw[:,None]*sw[None,:]
    vals,V=eigh(matrix,subset_by_index=[N-1,N-1],driver="evr")
    v=V[:,0]
    if v.sum()<0: v=-v
    tau=vals[0]
    check(v.min()>-5.e-10 and np.linalg.norm(matrix@v-tau*v)<3.e-11*tau,"ball Perron equation")
    # Weights are included in the exponent so a large outer
    # continuation need not itself be representable as a float.
    def integrate(outside):
        if outside:
            xmax=min(sqrt(n),(38. if refine==0 else 46.)/max(1.,a-gamma))
        else:
            xmax=min(cap,(38. if refine==0 else 46.)/(a+gamma))
        count=(86 if refine==0 else 112)+int(1.7*xmax)
        y,wy=quadr(xmax,count)
        if outside:
            shift=-alpha*np.log1p(2*a*y/n)
            y=-y
        else:
            shift=(alpha+1)*np.log1p(-2*a*y/n)
        f=np.exp(angle(y[:,None],x[None,:])+shift[:,None])
        return float(wy@(f@(v*sw))*norm/tau)
    inside=integrate(False)
    outside=integrate(True)
    logO=log(outside/inside)
    log_rho=alpha*log1p(-b)+log(tau)
    log_c=log_rho+.5*n*log(4*b)+logO
    check(log_c<0 and inside>0 and outside>0,"invalid radius")
    logK=-log1p(-exp(log_c))
    L=-(log_rho+logK)
    return L,logO,log_rho,N

def compare(n,b,refine,airy):
    L,logO,log_rho,N=physical_ball(n,b,refine)
    B=-expm1(-2*L/n)
    d=1-2*B
    check(0.<B<=.5,"sample below critical point")
    z=d*sqrt(n)
    H=sqrt(n)*(B/(1-B))**1.5
    t,k=top(H,refine)
    logR=log(.5*erfcx(z/sqrt(2.)))+.5*log(2*pi*n)-log(ndtr(z))
    p=(1-B)/B
    D=p*(log(t)-log1p(-B))
    logM=log_M(sqrt(n*B))
    # Compute the log of the ratio. Cancel the common, potentially
    # enormous, power of lambda before evaluation.
    error=.5*n*log(b/B)+logO-D+2*logM-logR
    omit_mass=error-p*log1p(-B)
    omit_odds=error+logR
    a=sqrt(n*b)
    if airy:
        # Independent Airy asymptotic and spectral coefficient.
        a0=sqrt(2*L)
        airy_error=(n*log(a/a0)-L+logO+C*n**(1/3)-1
                    +.75*a0*a0-2*beta*a0+2*log_M(a0))
        fit=((log_rho+.5*a*a+C*a*a*n**(-2/3))*n/(a*a)-1+.25*a*a)/(2*a)
        wrong=airy_error+2*beta*a0
    else:
        airy_error=fit=wrong=0.
    return np.array([error,logO+2*logM,airy_error,fit,omit_mass,omit_odds,wrong]),N,k,L

def main():
    blocks=[]
    for a,r in [(.25,[8,12]),(.5,[12,24,32]),(1.,[10,20,40,64]),(2.,[12,32,64,96]),(4.,[16,48,96])]:
        blocks.append(("a",a,[(s**3,a*a/s**3) for s in r]))
    for q in [.25,.625,1.,2.]:
        blocks.append(("H",q**3,[(s**3,q*q/s) for s in [20,80,320]]))
    for b in [.0625,.25,.4]:
        blocks.append(("b",b,[(n,b) for n in [512,8192,131072]]))
    for z in [1.,3.,8.]:
        blocks.append(("z",z,[(n,(1-z/sqrt(n))/2) for n in [4096,65536,1048576]]))
    print("A=original finite ball, G=tilted Gaussian half-line")
    print("type value n R L A G log(real/R20) log(O*M^2/I) log(real/R12) fitted_beta")
    # The last two columns apply only to the fixed-a blocks.
    total=0
    maxdiff=0.
    finals=[]
    for name,val,block in blocks:
        for n,b in block:
            old,_,_,_=compare(n,b,0,name=="a")
            new,N,k,L=compare(n,b,1,name=="a")
            diff=np.abs(old-new).max()
            maxdiff=max(maxdiff,diff)
            e,bound,ae,fit,om,oo,ow=new
            end=(" % .6f % .6f"%(ae,fit)) if name=="a" else "       -        -"
            print("%s %9.5f %9d %11.5f %13.5f %4d %4d % .6f % .6f %s"%(
                  name,val,n,1/sqrt(b),L,N,k,e,bound,end))
            total+=1
        finals.append((name,val,e,ae,om,oo,ow))
    print("checked",total,"original balls with two quadratures")
    print("largest error-column change %.3e"%maxdiff)
    check(maxdiff<.002,"grid change")
    ref={(name,val):[e,ae,om,oo,ow] for name,val,e,ae,om,oo,ow in finals}
    e,ae,om,oo,ow=ref["a",1.]
    check(abs(e)<.12 and abs(ae)<.12,"fixed-a asymptotic")
    check(abs(om)>.80 and abs(ow)>.80,"omitted tilt mass or intercept escaped")
    check(abs(ref["b",.4][0])<.12 and abs(ref["b",.4][3])>1.3,"missing interior factor")
    for name,val,e,ae,om,oo,ow in finals:
        check(abs(e)<.32,"last point in family %s %g"%(name,val))
    print("PASS two grids, 15 final radii and three deliberate omissions")
if __name__=="__main__":
    main()
