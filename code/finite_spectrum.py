"""Finite-support spectral check. No asymptotic law is assumed by the tests.

Differentiate a Galerkin eigenproblem at w=0, then compare with the
operator at positive width and a separate physical distance integral.
The one-dimensional check integrates the actual Euler equation.
"""
from math import atan, cos, exp, gamma, log, pi, sin, sqrt, tan
import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.integrate import quad as integral
from edge_left import check, quad, trial, direct


def projected(n, degree):
    a=(n-1)/2
    size=degree+9
    t,wt=quad(size,a+1)
    z,wz=quad(size,0,a)
    x=2*t[:,None]-1
    y=1-2*t[:,None]*z
    l=x+y
    basis=np.sqrt(2*np.arange(degree+1)+1)
    F=legvander(x[:,0],degree)*basis
    G=legvander(y,degree)*basis

    def matrix(w=None):
        if w is None:
            factor=-.75*a*l
        else:
            # Full triangle geometry, using (4-(r-s)^2)/(4rs).
            factor=((1+w*l/4)*(1-(w*(x-y)/2)**2)/((1+w*x)*(1+w*y)))**a
        L=2**(1+a)*(F.T @ (wt[:,None]*np.einsum("ij,j,ijk->ik",factor,wz,G)))
        check(abs(L-L.T).max()<2.e-9,"non-self-adjoint projection")
        return .5*(L+L.T)

    eig,V=np.linalg.eigh(matrix(0.))
    rho=eig[-1]
    u=V[:,-1]
    e=matrix()@u
    dtau=(u@e)/rho
    du=V[:,:-1]@((V[:,:-1].T@e)/(rho-eig[:-1]))
    ex=u[1]/(u[0]*sqrt(3.))
    dex=(du[1]-du[0]*sqrt(3.)*ex)/(sqrt(3.)*u[0])
    B=n+(a+1)*dex/ex**2-dtau/ex
    vol=pi**(n/2)/gamma(1+n/2)
    D=4**a*pi**a/gamma(1+a)
    C=vol*ex**(a+1)/(D*rho)
    t2,q=quad(degree+12)
    r=2*t2-1
    P=legvander(r,degree)*basis

    def finite(w):
        v,V1=np.linalg.eigh(matrix(w))
        p=P@V1[:,-1]
        ratio=(q @ (p*(1+w*r)**(1+a)))/(q @ (p*(1+w*r)**(-a)))
        h=np.expm1(log(ratio)/n)
        K=vol*ratio/(D*w**(1+a)*v[-1])
        return h,(h**(1+a)*K/C-1)/h
    return C,B,finite


def extrapolate(s,x):
    return sum(b*np.prod([-xj/(xi-xj) for j,xj in enumerate(x) if i!=j])
               for i,(xi,b) in enumerate(zip(x,s)))


def branch(theta):
    # Distance 1 convention in dimension one.
    beta=atan(sqrt(2)*tan(theta))
    omega=pi/2-2*beta+sqrt(2)*theta
    d=theta/(sqrt(2)*omega)
    A=1+d
    K=2-sqrt(2)*sin(theta)/(cos(theta)+theta*sin(theta))
    lam=K/omega
    def shape(y):
        x=abs(y)
        if x>A:
            return 0.
        if x<d:
            return cos(sqrt(2)*omega*x)
        if x<1-d:
            return cos(theta)/cos(beta)*cos(beta+omega*(x-d))
        return (sin(theta)-sin(sqrt(2)*omega*(x-1)))/sqrt(2)
    return A,K,lam,shape,[-A,-1+d,-d,d,1-d,A]


def checkeuler(A,K,lam,shape,breaks):
    def integrate(fn,x,y):
        return integral(fn,x,y,points=sorted(set(t for t in breaks if x<t<y)),
                        epsabs=3.e-13,epsrel=3.e-13)[0]
    M=integrate(shape,-A,A)
    def near(x):
        return integrate(shape,x-1,x+1)
    def defect(x):
        return abs(lam*shape(x)-max(0.,K*near(x)-(K-1)*M))
    err=max(defect(x) for x in np.linspace(0,A+1,135))
    check(err<3.e-12,"physical Euler equation")
    # Integrate the original objective, without differentiating it.
    norm2=integrate(lambda x:shape(x)**2,-A,A)
    more=[t+s for t in breaks for s in (-1,1) if -A<t+s<A]
    I=integral(lambda x:shape(x)*near(x),-A,A,epsabs=1.e-11,
               points=sorted(set(breaks[1:-1]+more)))[0]
    ratio=(M*M-lam*norm2)/(M*M-I)
    check(abs(ratio/K-1)<1.e-10,"direct penalty quotient")
    return err


def main():
    print("n      C           B         full spectrum B   physical B")
    for n in [1,2,3,4,5,7,8,16]:
        C0,B0,_=projected(n,24)
        C,B,f=projected(n,38)
        check(abs(C0/C-1)<1.e-6 and abs(B0-B)<1.e-6,"projection degree")
        vals=[f(w) for w in (.0004,.0008,.0016,.0032)]
        h,b=zip(*vals)
        Bf=extrapolate(b,h)
        check(abs(Bf-B)<1.e-5,"finite radius extrapolation")
        U,a,Cp=trial(n,44)
        check(abs(C/Cp-1)<1.e-8,"moment and survival routes")
        hs=[.0001,.0002,.0004,.0008]
        Bp=extrapolate([(direct(n,y,U,a,98)/Cp-1)/y for y in hs],hs)
        check(abs(Bp-B)<2.e-4,"physical distance extrapolation")
        if n==1:
            check(abs(B-1.)<1.e-12,"first correction in dimension one")
        if n==3:
            check(abs(Bp-n)>.2,"perturbation omitted")
        print(f"{n:2d} {C:.9e} {B:12.7f} {Bf:14.7f} {Bp:14.7f}")
    print("8 first corrections passed. Frozen spectral dependence rejected.")
    print("     A              K             lambda")
    last=(1.e100,1.)
    for h in [.03,.125,4/pi-1]:
        d=pi*h/(4-pi)
        A=(1+d)/2
        b=(1-d)/2
        K=(4-pi)*(1+h)/(2*h)
        def shape(y):
            return 1. if abs(y)<=b else (0. if abs(y)>A else cos(pi*(abs(y)-b)/(2*d)))
        checkeuler(A,K,1+h,shape,[-A,-b,b,A])
        print(f"{A:12.9f} {K:14.10f} {1+h:14.10f}")
    for theta in [0.,.025,.1,.2,.4,.6,atan(1/sqrt(2))]:
        data=branch(theta)
        checkeuler(*data)
        A,K,lam=data[:3]
        check(K<last[0] and lam>last[1],"parameter direction")
        last=(K,lam)
        print(f"{A:12.9f} {K:14.10f} {lam:14.10f}")
    print("10 interval profiles passed both the Euler and the tail quotient tests.")


if __name__=="__main__":
    main()
