"""Exact inequalities for the two-dimensional Gaussian second variation."""
from fractions import Fraction as F
from math import comb, factorial


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def bessel(n, last=40):
    term = total = F(6**n, factorial(n))
    for j in range(1, last+1):
        term *= F(-36, j*(n+j))
        total += term
    ratio = F(36, (last+1)*(n+last+1))
    require(ratio < 1, 'alternating tail')
    other = total - ratio*term
    return min(total, other), max(total, other)


def elo(x):
    # Lower bound on exp(-x), positive x
    require(x > 0, 'positive exponent input')
    term = val = F(1)
    for j in range(1, 42):
        term *= -x/j
        val += term
    return val


def bernstein(coeff, left, right):
    # Power coefficients after x=left+(right-left)*t, then Bernstein on [0,1].
    d = len(coeff)-1
    shifted = [sum(coeff[j]*comb(j,i)*left**(j-i) for j in range(i,d+1)) *
               (right-left)**i for i in range(d+1)]
    return [sum(shifted[i]*F(comb(j,i),comb(d,i)) for i in range(j+1))
            for j in range(d+1)]


def main():
    X = F(13,100)
    require(sum(F(1, factorial(j))*(1/X)**j for j in range(6)) > F(403,3),
            'upper endpoint for x')
    a0, a1 = bessel(0), bessel(1)
    require(0 < a0[0] < a0[1] < F(1,20), 'J0 range')
    require(-F(1,4) < a1[0] < a1[1] < 0, 'J1 range')
    N = 24
    tail = 36*(36*X)**N / factorial(N+1)/(1-36*X/(N+2))
    require(tail < F(1, 10**7), 'series tail')
    c = [-bessel(n)[1]*6**n for n in range(1,N+1)]
    c[0] += -1-2*a0[1]+a1[0]/6-tail
    c[1] += 1+a0[0]
    print('tail bound < 10^-7, x <= 13/100')
    for A,B,T in ((0,112,0),(112,124,120),(124,128,126),(128,130,130)):
        a,b,t = F(A,1000),F(B,1000),F(T,1000)
        coeff = c[:]
        if t:
            slope = 1/t**2-1/t+36
            require(1+(a-t)*slope > 0, 'positive tangent factor')
            lower = elo(1/t-36*t)/t
            require(lower > 0, 'exponential lower bound')
            coeff[0] += lower*(1-t*slope)
            coeff[1] += lower*slope
        bs = bernstein(coeff,a,b)
        print(f'x in [{a},{b}] at t={t}, min coefficient {float(min(bs)):.9f}')
        bound = {0:119,112:158,124:60,128:17}[A]
        require(min(bs) > F(bound,10000), 'incorrect Bernstein table entry')
    print('Gaussian k=2: strict second variation for every s >= 27/4')


if __name__ == '__main__':
    main()
