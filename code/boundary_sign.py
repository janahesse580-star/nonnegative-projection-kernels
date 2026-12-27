"""Numerical test of the strict coalescence bound in Part IV.

Transform X=2 H x, remove exp(-X/2), and use the probability weight
exp(-X) dX. This test uses Laguerre nodes, without a finite cutoff.
The argument for the sign is analytic. These runs only test normalizations.
"""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
import numpy as np
from scipy.special import roots_laguerre
from scipy.linalg import eigh, solve

def test(H,order):
    y,wt = roots_laguerre(order)
    w = np.sqrt(wt)
    M = np.exp(-np.subtract.outer(y,y)**2/(8*H**2))*w[:,None]*w[None,:]
    eig,vec = eigh(M)
    t = eig[-1]  # scaled eigenvalue 2 H tau / phi(0)
    row = np.exp(-y*y/(8*H**2))*w
    q = vec[:,-1]
    q = q*t/np.dot(q,row)
    du = -H+np.dot(row*y,q)/(2*H*t)
    z = 2*H*(1-np.dot(row,solve(t*np.eye(order)+M,row,assume_a="pos")))/t
    bound = 4*H*(1/t-1)
    side = eig[:-1]
    weights = (vec[:,:-1].T@row)**2
    residual = 4*H/t * np.dot(weights,side/(t*t-side*side))
    if not (0 < t < 1 and bound > 0 and residual > 0):
        raise ArithmeticError("nonpositive lower bound or residual")
    if abs(du+z-bound-residual)>3e-10:
        raise ArithmeticError("reduced resolvent identity")
    if abs(du+z-(bound+2*residual))<2e-7 and H<=2:
        raise ArithmeticError("doubled residual not detected")
    return np.array([bound,residual,du+z])

def main():
    print("H    lower bound     spectral excess     u'(0)+Z(0)")
    for h in (0.5,1,2,4,8,16,32,64):
        a=test(h,140)
        b=test(h,200)
        if np.max(np.abs(a-b))>1.e-9:
            raise ArithmeticError("quadrature discrepancy")
        print(f"{h:4g} {b[0]:.9f}   {b[1]:.8e}   {b[2]:.9f}")
    print("PASS Laguerre comparison and doubled-term control")

if __name__=="__main__":
    main()
