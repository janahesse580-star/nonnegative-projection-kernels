"""Direct interval check of the resummed planar margin in Part IX.

Avoids the four tangents, the alternating Bessel series at 12, and the
Bernstein conversion of planar_gain.py. The analytic input for the tail
is |J_n(12)| <= 6^n/n! from the spherical characteristic function.
The extra terms E/x and exp(36x) E/x are bounded as increasing functions.
"""
from math import factorial
from flint import arb, ctx


def run():
    ctx.prec = 192
    order = 36
    X = arb(13)/100
    j = arb(12).bessel_j(0)
    b = arb(12).bessel_j(1)/6
    c = [arb(12).bessel_j(n)*6**n for n in range(1,order+1)]
    tail = (36*(36*X)**order/factorial(order+1))/(1-36*X/(order+2))
    def margin(l, r):
        x = l.union(r)
        # E(x)=exp(-1/x) extends by zero. E/x and E*exp(36x)/x
        # increase since 0 < x <= .13. Use the lower endpoint directly.
        e0 = arb(0) if l==0 else (-1/l).exp()
        e1 = (-1/r).exp()
        h = 1-e0.union(e1)
        extra = arb(0) if l==0 else e0*(1+(36*l).exp())/l
        series = arb(0)
        for a in reversed(c):
            series = a+x*series
        return extra+h*h*(1+x*(1+j)+b)-2*h*(1+j)-series-tail
    cells = [(arb(0),X,0)]
    accepted = depth = 0
    while cells:
        a,z,d = cells.pop()
        if margin(a,z) > arb(1)/1000:
            accepted += 1
            depth = max(depth,d)
        else:
            if d >= 23:
                raise ArithmeticError("unresolved interval")
            mid = (a+z)/2
            cells.extend([(a,mid,d+1),(mid,z,d+1)])
    if not tail < arb("1e-16"):
        raise ArithmeticError("unresolved tail")
    if not (arb(200).bessel_j(0) > arb("-0.016") and
            arb(200).bessel_j(0) < arb("-0.015") and
            arb(200).bessel_j(1) > arb("-0.055") and
            arb(200).bessel_j(1) < arb("-0.054")):
        raise ArithmeticError("hard radius bounds")
    print("192 bits, 36 terms, absolute series tail < 1e-16")
    print("Full planar margin (1-E)^2 V > 1/1000 on (0,13/100].")
    print("Accepted boxes:",accepted,"maximum dyadic depth:",depth)
    print("Hard-radius J0 and J1 inclusions at 200 verified.")


if __name__ == "__main__":
    run()
