"""Independent checks for the spherical multipliers. No random inputs."""
import mpmath as mp
from scipy.special import roots_jacobi
import numpy as np


mp.mp.dps = 75


def phi(n, u):
    return mp.hyp0f1(mp.mpf(n)/2, -u*u/4)


def real_spherical(n, u):
    t, w = roots_jacobi(128, (n-3)/2, (n-3)/2)
    return float(np.cos(float(u)*t) @ (w/w.sum()))


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def main():
    worst = 0.
    count = 0
    max_gap = -100
    for k in [3, 4, 5, 6, 8, 13, 21, 32, 65, 128, 256]:
        for val in (".001", ".026", "1", "4", "5.011", "7.50", "15", "30", "60", "80"):
            u = mp.mpf(val)
            j, b = phi(k,u), phi(k+2,u)
            uj = u*mp.diff(lambda v: phi(k,v), u)
            A = uj+(k+2)*(b-j)
            identity = u**4*phi(k+6,u)/(k*(k+2)*(k+4))
            gap = uj+k*(b-j)*(1-j)/(1-b)-2*(1+j)
            check(all(mp.isfinite(v) for v in (j,b,uj,A,gap)), "nonfinite multiplier")
            check(abs(A-identity)<mp.mpf('1e-64'), "spherical recurrence")
            check(j>=-mp.mpf(1)/4 and A<=mp.mpf(4)/k, "real bounds")
            check(gap<=-mp.mpf(1)/6, "sign")
            max_gap = max(max_gap, gap)
            direct=real_spherical(k,u)
            err = abs(direct-float(j))
            check(np.isfinite(direct) and err<1.e-11,"sphere quadrature")
            if k==256 and val==".026":
                print("k=256 u=.026: j =",mp.nstr(j,22),"b =",mp.nstr(b,22))
            worst=max(worst,err)
            count+=1
    print(count,"checks, max quadrature error",f"{worst:.3e}",
          "largest sampled symbol",mp.nstr(max_gap,9))
    print("All entries finite. The analytic bounds are independent of this sample.")


if __name__=="__main__":
    main()
