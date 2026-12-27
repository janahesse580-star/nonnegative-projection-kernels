"""Exact coefficient checks for Part III, including the compact-kernel test.

These rational identities check the formal calculations only. The analytic
factorization, contour argument, form limit and residual estimates are
proved in the paper.
"""
from fractions import Fraction as Q
from math import comb, factorial

def check(equation, name):
    if not equation:
        raise ArithmeticError(name)

def verify():
    # x=s**2. Invert (exp(x/2)-1)/(x/2) to order two.
    a=[Q(1,2**j*factorial(j+1)) for j in range(3)]
    inv=[Q(1)]
    for j in [1,2]:
        inv.append(-sum(a[k]*inv[j-k] for k in range(1,j+1)))
    d0=inv[1]/2
    d2=(inv[2]-d0**2)/2
    check((d0,d2)==(Q(-1,8),Q(1,384)), "centered transform")
    # Log derivative g0 has coefficient 2 d0 at s.
    g1=2*d0
    res=g1*(d0+Q(1,2))+g1*g1/2
    weight=-res/2
    check(weight==Q(1,32), "weighted integral")
    # Integrals of the second and fourth powers on the missing half-line.
    i2=factorial(2)*(a[1]+d0)/2
    i4=factorial(4)*(a[2]+d0*a[1]+d2)/2
    check((i2,i4)==(Q(1,8),Q(5,32)), "negative input")
    l4=-i4/3+i2-2*(2*d2+weight)
    check(l4==0, "quartic pairing")
    # Coefficients in units of kappa. The linear integral is -kappa.
    integral_d_squared=Q(3,2)+1
    integral_v_squared_minus_y_squared=integral_d_squared-2
    l3=integral_v_squared_minus_y_squared+1-1
    check(4*l3==2, "cubic pairing")
    heat=Q(1,2)-2+Q(4,3)
    check(heat+4*l4==Q(-1,6), "whole-line coefficient")
    # j=4(1-r^2)^3/pi, radial power integrals by binomial expansion.
    def radial(p):
        return sum(Q((-1)**k*comb(3,k),p+2*k+1) for k in range(4))
    mass=8*radial(1)
    moment2=8*radial(3)
    diffusion=moment2/4
    # Integral of |sin(theta)|^3 over the circle is 8/3.
    moment3_times_pi=4*Q(8,3)*radial(4)
    defect=moment3_times_pi/(12*diffusion)
    check(mass==1 and diffusion==Q(1,20), "normalization of compact kernel")
    check(defect==Q(512,2079), "boundary defect times pi")
    check(-i4/3+i2-4*d2!=0 and heat!=Q(1,6), "negative controls")
    print("D0, D2, residue, weighted square:",d0,d2,res,weight)
    print("L3/kappa, L4, log coefficient at H^2:",l3,l4,heat+4*l4)
    print("j mass, diffusion, absolute cubic moment times pi, defect times pi:",
          mass,diffusion,moment3_times_pi,defect)
    print("PASS exact coefficient arithmetic; analytic inputs in Part III")

if __name__=="__main__":
    verify()
