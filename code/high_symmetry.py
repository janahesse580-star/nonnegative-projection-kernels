"""Two-support singular-vector test in logarithmic radial coordinates.

This diagnostics file evaluates finite-dimensional kernels only. Its
limits are derivatives of the squared primitive norm from FiniteProfiles.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
from math import sqrt
import numpy as np
from scipy.special import roots_legendre


def check(cond,why):
    if not cond:
        raise ArithmeticError(why)


def squared(n,q,d,order):
    # u = x/(q^2-1), x = alpha log(A/r).
    p=1/(q*q-1)
    a=(n-1)/2
    A,B=q+d,q-d
    X,W=roots_legendre(order)
    X,W=16*(1+X),16*W
    Y=X[None,:]
    def K(U):
        # Exact log(psi(r,s)/psi(A,B)), without cancellation near
        # the corner. A constant prefactor cancels from the modes.
        dr=A*np.expm1(-U/(a*p))
        ds=B*np.expm1(-Y/(a*p))
        dq=(dr+ds)/2
        dd=(dr-ds)/2
        m=dq*(2*q+dq)/(q*q-1)
        v=-dd*(2*d+dd)/(1-d*d)
        check(np.min(m)>-1 and np.min(v)>-1,"support of the cubature")
        return np.exp(a*(np.log1p(m)+np.log1p(v))+(1-.5/a)*(U+Y)/p)
    w=np.sqrt(W)
    Mat=K(X[:,None])*w[:,None]*w[None,:]
    left,sing,right=np.linalg.svd(Mat,full_matrices=False)
    check(sing[0]>2*sing[1],"leading singular value")
    u=left[:,0]/w
    def radius(x):
        return A*np.exp(-x/(a*p))
    # Split the primitive quadratic form at x=y. Use the exact
    # singular equation to reconstruct the vector off the grid.
    nu=n/(2*a*p)
    v=X[:,None]+Y/(1+nu)
    other=((K(v[:,:,None])@(w*right[0]))/sing[0])
    val=((W*radius(X)*u) @ (other*radius(v)) @ (W*np.exp(-nu*X/(1+nu))))
    return 2*val/(p*(1+nu))


def ratio(n,q,order):
    # The physical unit derivative is held fixed on each side.
    d=2.e-5*min(q-1,1/q)
    m=squared(n,q,0,order)
    a=squared(n,q,d,order)
    b=squared(n,q,-d,order)
    return m/(2*(q*q-1)),(a-b)/(4*d*q*(q*q-1))


def main():
    print("radius   n      H / limit      opposite derivative / limit")
    for q in [1.0001,1.05,1.2,sqrt(2),1.7,2,3,4,6]:
        for n in [2**24+1,2**30+1]:
            lo=ratio(n,q,36)
            hi=ratio(n,q,52)
            check(max(abs(a-b) for a,b in zip(lo,hi))<5.e-6,
                  "cubature order")
            check(hi[1]>0,"orientation")
            if n>2**29:
                check(max(abs(a-1) for a in hi)<.002,"large-n limit")
            print(f"{q:7.4f} {n:10d}  {hi[0]:12.7f}   {hi[1]:12.7f}")
            if q==3:
                check(abs(hi[1]*q*q-1)>1,"missing radial Jacobian")
    print("18 cases passed. Opposite shift and radius normalization checked.")


if __name__=="__main__":
    main()
