"""Independent interval, matrix and sequence tests. Floating point only."""
from math import atan, sqrt
import numpy as np
from scipy.integrate import quad
from finite_spectrum import branch,checkeuler
from cross_bound import Q,certified,check


def first(x):
    return (x.l+x.h)/(2*Q)


def main():
    z,C,omega,c=map(first,certified())
    theta=atan(z)
    A,K,lam,f,knots=data=branch(theta)
    checkeuler(*data)
    t=1/omega
    check(abs(1-1/K-c)<1.e-14 and abs(lam/K-t)<1.e-14,"normalization")
    def integrate(fn):
        return quad(fn,-A,A,points=knots[1:-1],epsabs=1.e-12)[0]
    M=integrate(f)
    N2=integrate(lambda x:f(x)**2)
    def near(x):
        a,b=max(-A,x-1),min(A,x+1)
        return quad(f,a,b,points=[u for u in knots if a<u<b],epsabs=2.e-13)[0]
    I=integrate(lambda x:f(x)*near(x))
    check(abs(t*N2-c*M*M)<2.e-12,"Euler balance")
    check(abs(I/(sqrt(2*N2)*M)-C)<2.e-9,"physical ratio")
    print(f"A {A:.10f} t {t:.10f} c {c:.10f} physical C {I/(sqrt(2*N2)*M):.10f}")
    # Integrate the interval kernel exactly over every square pixel.
    def cdf(q):
        q=np.clip(q,-1,1)
        return .5+q-.5*q*np.abs(q)
    last=1.
    for m in [96,192,384]:
        h=2*A/m
        d=np.subtract.outer(np.arange(m),np.arange(m))
        Qm=h*(cdf(1/h-d)-cdf(-1/h-d)-c)
        L=np.linalg.eigvalsh(Qm)
        err=max(abs(L[-2:]-t))
        check(err<last and L[-1]<t+1.e-12,"translation eigenspace")
        check(max(-L[0],L[-3])<t-.1,"other modes")
        print(f"cells {m:3d} min {L[0]:.8f} top three",*(f"{x:.8f}" for x in L[-3:]))
        last=err
    check(last<.0001,"two upper modes")
    print("N   half-weights      full-weights      opposed-shift gap / shift^2")
    for n in [32,64,128,256,512,1024]:
        a=np.array([f(i/n) for i in range(-2*n,2*n+1)])
        r=np.correlate(a,a,"full")[len(a)-1:]
        scale=sqrt(2*n)*a.sum()*np.linalg.norm(a)
        x=(r[0]+2*r[1:n].sum()+r[n])/scale
        y=x+r[n]/scale
        # Translate the two sequences oppositely by one mesh cell.
        gap=(r[n-1]-r[n+1]+.5*(r[n-2]-r[n+2]))/scale
        check(x<C and y>C and C-x<.1/n**2,"edge half weight")
        check(.5<gap*n*n<5.,"quadratic order")
        print(f"{n:4d} {x:.10f}      {y:.10f}           {gap*n*n:.7f}")
    print("Direct integrals, matrix modes and 6 integer windows passed.")
    print("Full edge weights rejected.")


if __name__=="__main__":
    main()
