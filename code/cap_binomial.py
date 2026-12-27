"""Independent cap and lower-endpoint scaling tests for Part VI.

For odd normal dimension m the beta CDF equals a binomial upper tail.
This file uses the original two radii, a many-digit law of cosines, and
a finite sum, then checks the ratio by a separate hypergeometric formula.
This is a floating-point diagnostic, not a certificate of uniformity.
"""
from mpmath import mp


def finite_polynomial(x, j):
    # The common binomial factor cancels in all quotients.
    odds = x / (1-x)
    term = total = mp.mpf(1)
    for r in range(j, 2*j-1):
        term *= odds*(2*j-1-r)/(r+1)
        total += term
    return total*x**j*(1-x)**(j-1)


def quotient(m, exponent, z, l1, l2):
    j = (m-1)//2
    with mp.workdps(exponent + 92):
        b = mp.mpf(10)**exponent
        a = b/(1+b)
        S = 2*(1+b)/(1+2*b)
        def radius(ell):
            return mp.sqrt(S)*(S*mp.exp((mp.mpf(z)/2-ell)/b))**(mp.mpf(1)/m)
        r, t = radius(l1), radius(l2)
        c = (r*r + t*t - 4)/(2*r*t)
        if not (-1 < c < 0):
            raise ArithmeticError("cap branch")
        x, x0 = (1+c)/2, (1-a)/2
        v = finite_polynomial(x,j)/finite_polynomial(x0,j)
        logscale = mp.log(v)
        p = b*mp.log(S)*2+z-l1-l2
        limit = 1+z-l1-l2
        tiny = 1/(1+b)
    with mp.workdps(75):
        # Use the substitution 4x(1-x) and retain the small displacement.
        gap = 2*mp.sinh((l1-l2)/(2*b*m))**2-(2-tiny)*mp.expm1(-p/(b*m))
        denom = tiny*(2-tiny)
        shift = gap*(2*(1-tiny)-gap)/denom
        def hyp(y):
            return mp.hyp2f1(j,mp.mpf("0.5"),j+1,y)
        log_alt = j*mp.log1p(shift)+mp.log(hyp(denom*(1+shift))/hyp(denom))
        if abs(logscale-log_alt) >= mp.mpf("1e-60"):
            raise ArithmeticError("independent cap evaluations disagree")
        return float(abs(logscale-limit))


def main():
    print("Odd-dimensional beta cap, log absolute disagreement below 1e-60")
    for power in [6, 120, 1200]:
        errors=[]
        for m in [65, 257, 1025, 4097]:
            error=max(quotient(m,power,*v) for v in
                      [(1,0,0),(1,1,3),(-1,4,1),(-3,1,2)])
            errors.append(error)
        if not all(0<b<a/2 for a,b in zip(errors,errors[1:])) or errors[-1]>.008:
            raise ArithmeticError("finite-size log ratio")
        print("b=10^%d, errors in log limits at m=65,257,1025,4097"%power,
              " ".join("%.6g"%e for e in errors))
    print("48 independent cap comparisons passed.")


if __name__ == "__main__":
    main()
