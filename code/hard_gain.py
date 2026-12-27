"""Rational certificate for a strict gain in the hard radius problem.

Inputs are exact. No values of special functions are taken from libraries.
J_0, J_1 and their enclosures below are used only at argument 200.
"""
from fractions import Fraction as F
from math import factorial


def require(value, message):
    if not value:
        raise ArithmeticError(message)


def enclose(n, last=350):
    # J_n(200) = sum (-1)^j 100^(2j+n)/(j! (n+j)!).
    term = total = F(100**n, factorial(n))
    for j in range(1, last+1):
        term *= F(-10000, j*(j+n))
        total += term
    r = F(10000, (last+1)*(last+1+n))
    require(r < 1, "terms need not decrease in the tail")
    other = total - term*r
    return min(total, other), max(total, other)


def main():
    j0, j1 = enclose(0), enclose(1)
    for n, (low, high) in enumerate((j0, j1)):
        require(high-low < F(1, 10**75), "width")
        print(f"J_{n}(200) near {float(low):+.14f}, bracket width < 10^-75")
    require(-F(16, 1000) < j0[0] <= j0[1] < -F(15, 1000), "J_0")
    require(-F(55, 1000) < j1[0] <= j1[1] < -F(54, 1000), "J_1")
    # k=1, u=7*pi/2, use pi>3. k=2, u=200, drop positive -J_0 term.
    u = F(21, 2)
    c1 = (u - 1/u - 5)/8
    c2 = ((200 - F(4, 200))*F(54, 1000) - 8)/16
    require(min(c1, c2) > F(1, 6), "quadratic gain")
    print("coefficient of z^2 exceeds", c1, "for k=1 and", c2, "for k=2")
    R, a, z = F(3, 1000), F(1, 200), F(1, 10**6)
    # cosh(1) < 2 by exp(1)<3. Thus |Z| < 3 in the complex disk.
    require(3*R + 9*R**2/4 < a*(2-a), "Rouche comparison")
    # |g| <= exp(3R/2) <= 1/(1-3R/2), so that |I| < 2.
    require((1+a)**2/(1-3*R/2) < 2, "holomorphic bound")
    tail = 2*(z/R)**4/(1-(z/R)**2)
    eta = F(1, 10**13)
    require(z*z/6-tail > eta, "explicit gain")
    print("uniform lower bound for I(10^-6)-1:", z*z/6-tail, "> 10^-13")
    # A common downward shift by eta/4 in v costs at most this factor.
    delta = eta/4
    s0 = 2*10**15
    require(s0*delta == 50 and 2**50 > 4/eta, "smoothing cutoff")
    require((1+eta)*(1-delta)**2 > 1+eta/3, "smooth gain")
    print("smooth gain exceeds 10^-13/3 for s >= 2*10^15")
    # If the moving-endpoint derivative term were deleted the certificate
    # could not hold: the k=2 scaled second variation would be negative.
    require(6*F(16, 1000)+2*F(1, 100)*F(55, 1000)-2 < 0,
            "missing boundary term went undetected")
    print("wrong boundary derivative rejected; all rational checks passed")


if __name__ == "__main__":
    main()
