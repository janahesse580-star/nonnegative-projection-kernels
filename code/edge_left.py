"""Physical radial test for the left endpoint, independent of edge_spectrum.

Build a positive-mode approximation by Jacobi quadrature over the triangle.
Use the survival integral, not its first-moment shortcut, to set the width.
Evaluate volume and true angle probabilities in the resulting radial window.
"""
from math import pi, sqrt, gamma, cos, cosh
import numpy as np
from numpy.polynomial.legendre import legvander, legval, legint
from scipy.special import roots_jacobi, roots_legendre, betainc
from scipy.optimize import brentq


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def quad(n,lg=0.,rg=0.):
    # Weight t^lg (1-t)^rg on (0,1).
    t,w=roots_jacobi(n,rg,lg)
    return .5*(1+t),w*2**(-1-lg-rg)


def trial(n,degree):
    alpha=(n-1)/2
    size=degree+3
    t,wt=quad(size,alpha+1)
    z,wz=quad(size,0,alpha)
    norm=np.sqrt(2*np.arange(degree+1)+1)
    A=legvander(2*t-1,degree)*norm
    B=legvander(1-2*t[:,None]*z,degree)*norm
    M=2**(1+alpha)*(A.T @ (wt[:,None]*np.einsum("j,ijk->ik",wz,B)))
    check(abs(M-M.T).max()<3.e-10,"nonsymmetric Galerkin form")
    rho,vec=np.linalg.eigh(.5*(M+M.T))
    rho=rho[-1]
    if n==1:
        check(abs(rho-4/pi)<1.e-11,"sine eigenmode")
    if n==3:
        mu=brentq(lambda x:1+cos(x)*cosh(x),1.6,2.2)
        check(abs(rho-4/mu**2)<1.e-11,"clamped-free mode")
    p=vec[:,-1]*norm/(2*vec[0,-1])
    survival=legint(-p,lbnd=1.)
    def U(x):
        return np.clip(legval(x,survival),0.,1.)
    nodes,weights=roots_legendre(96)
    B0=weights @ (2*U(nodes)-U(nodes)**2)-1
    scale=(alpha+2)/((alpha+1)*B0)
    check(abs(scale*(weights @ (nodes*legval(nodes,p)))-1)<1.e-7,
          "first moment versus survival")
    cap=2**(n-2)*gamma(n/2)/(sqrt(pi)*gamma((n+1)/2))
    if n==1:
        wrong=2**(n-2)*gamma(n/2)/(sqrt(pi)*gamma(1+n/2))
        check(abs(cap-.5)<1.e-14 and abs(wrong-.5)>.05,"direction law")
    const=1/(n*cap*rho*scale**(alpha+1))
    return U,scale,const


def direct(n,h,U,a,order):
    alpha=(n-1)/2
    nodes,weights=roots_legendre(order)
    # Constant core plus the actual layer.
    core=(1-h*a)**n
    w=n*h*a*weights*(1+h*a*nodes)**(n-1)
    l1=core+w@U(nodes)
    l2sq=core+w@(U(nodes)**2)
    gain=(l1*l1-(1+h)**n*l2sq)/(n*h)
    # x=2t-1, y=-x+2tz, r+s-2=delta. Use beta CDF without
    # replacing the two radii in the denominator by their limits.
    t,wt=quad(order,alpha+1)
    z,wz=quad(order,alpha)
    t=t[:,None]
    x=2*t-1
    y=-x+2*t*z
    r,s=1+h*a*x,1+h*a*y
    delta=2*h*a*t*z
    if n==1:
        angular=.5
    else:
        q=delta*(4+delta)/(4*r*s)
        check(np.all((q>0)&(q<1)), "cap domain")
        angular=betainc(alpha,alpha,q)/delta**alpha
    body=U(x)*U(y)*(r*s)**(n-1)*angular
    tail=4*a*a*(2*a)**alpha*(wt @ body @ wz)
    return gain/(n*tail)


def main():
    print("n     C (quadrature)       physical trial / C for h=1e-3,1e-4,1e-6")
    for n in (1,2,3,4,5,7,8,16):
        _,_,test=trial(n,24)
        U,a,C=trial(n,38)
        check(abs(test/C-1)<1.e-6,"spectral convergence")
        vals=[]
        for h in [1.e-3,1.e-4,1.e-6]:
            s1=direct(n,h,U,a,68)/C
            s2=direct(n,h,U,a,96)/C
            check(np.isfinite(s2) and abs(s1-s2)<1.e-6,"physical quadrature")
            vals.append(s2)
        check(abs(vals[-1]-1)<.0005,"left coefficient")
        check(abs(.5*vals[-1]-1)>.4,"lost direction factor")
        print(f"{n:2d}   {C:.11e}",*(f"{x:.8f}" for x in vals))
    print("24 physical tests passed. Wrong constant rejected.")


if __name__=="__main__":
    main()
