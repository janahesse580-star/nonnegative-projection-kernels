"""Generate the embedded quadratic Bezier segments in Part I of CompletePaper.tex.

Illustration only. For rigorous bounds run curvature_integer.py.
"""
import mpmath as mp

mp.mp.dps=44

def param(z):
    A=mp.erfc(-z)/2
    l=mp.exp(-z*z)/mp.sqrt(mp.pi)/A
    b=z+l/2
    u=-mp.log(A)/l-l/4
    return l,u*u+(1-l*b)/2

def ordinate(v):
    left,right=mp.mpf(-55),mp.mpf(5)
    target=10**v
    for _ in range(80):
        z=(left+right)/2
        if param(z)[0]>target:
            left=z
        else:
            right=z
    l,C=param(z)
    if not (abs(l-target)<mp.mpf('1e-18')*target and 0<C<mp.mpf('.54')):
        raise ArithmeticError("mode or curvature outside range")
    return 18+224*C

def segment(x,y):
    return "(%.3f,%.3f)"%(x,y)

def main():
    n=64
    y=[ordinate(mp.mpf(i)*4/n-6) for i in range(2*n+1)]
    for i in range(0,2*n,2):
        pts=[segment(36+352*(i+j)/(2*n),f) for j,f in
             enumerate((y[i],2*y[i+1]-(y[i]+y[i+2])/2,y[i+2]))]
        print("\\qbezier"+"".join(pts))

if __name__=="__main__":
    main()
