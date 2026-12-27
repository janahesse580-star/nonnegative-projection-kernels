"""An integer-only piecewise-linear test of the interval average."""
from fractions import Fraction as F

N=21
a=[5000,4980,4920,4832,4724,4597,4452,4289,4109,3913,3701,3475,
   3234,2981,2716,2439,2154,1859,1557,1249,937,621,306]
b=a[:0:-1]+a
r=[sum(u*v for u,v in zip(b,b[h:])) for h in range(len(b))]
S=sum(b)
D=2*r[0]+r[1]
H=12*r[0]+24*sum(r[1:N-1])+23*r[N-1]+12*r[N]+r[N+1]
if (S,D,H)!=(141090,1622305592,205552040664):
    raise ArithmeticError("certificate input")
val=F(H*H,96*N*D*S*S)
if not F(8055896,10**7)**2<F(8055898,10**7)**2<val<F(8055899,10**7)**2:
    raise ArithmeticError("squared interval quotient")
# Independent direct integration over mesh squares. On a cut square
# the event restricts to u < v or u > v for the two local coordinates.
def piece(i,j):
    a0,a1=b[i],b[i+1]-b[i]
    c0,c1=b[j],b[j+1]-b[j]
    if abs(i-j)>N:
        return F(0)
    if abs(i-j)<N:
        return F((2*a0+a1)*(2*c0+c1),4)
    if i-j==-N:
        a0,a1,c0,c1=c0,c1,a0,a1
    return F(a0*c0,2)+F(a0*c1,3)+F(a1*c0,6)+F(a1*c1,8)


b=[0]+b+[0]
I=sum(piece(i,j) for i in range(len(b)-1) for j in range(len(b)-1))
if 12*I!=H:
    raise ArithmeticError("polygon integration")
print("S D H:",S,D,H)
print("Squared quotient:",val)
print("Both integrations verified 0.8055898 < quotient < 0.8055899.")
