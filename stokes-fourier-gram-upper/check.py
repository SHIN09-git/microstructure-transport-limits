from fractions import Fraction as F
from decimal import Decimal, localcontext

def atan_bounds(k, terms):
    s=sum(((-1)**j*F(1,(2*j+1)*k**(2*j+1)) for j in range(terms)),F(0))
    t=s+(-1)**terms*F(1,(2*terms+1)*k**(2*terms+1))
    return min(s,t),max(s,t)
a,b=atan_bounds(5,24);c,d=atan_bounds(239,10)
p,q=16*a-4*d,16*b-4*c
assert F(314159,100000)<p<q<F(314160,100000)
# Switch to a small rational pi bracket after certification.
D=10**24
p,q=F(3141592653589793238462643,D),F(3141592653589793238462644,D)
a,b=atan_bounds(5,24);c,d=atan_bounds(239,10)
assert p<16*a-4*d<16*b-4*c<q
err=(q-p)/(p*p)
def jac(N,sgn):
    def J(n):
        if n==0: return F(1,2)
        return -F((0,1,0,-1)[n%4],n)/p
    return [[(2*i*i if i==j else 0)+4*(N*N+1)*(
        (J(abs(i-j))+J(i+j))/2+(sgn*(N+1)*err if i==j else 0))
        for j in range(N+1)] for i in range(N+1)]
def inv00_spd(a):
    # Eliminate all other indices first; positive pivots certify positive definite.
    for k in range(len(a)-1,0,-1):
        t=a[k][k];assert t>0
        for i in range(k):
            for j in range(i,k):
                v=a[i][j]-a[i][k]*a[j][k]/t
                a[i][j]=a[j][i]=v
    assert a[0][0]>0
    return 1/a[0][0]
def fmt(x):
    with localcontext() as ctx:
        ctx.prec=40
        return f"{Decimal(x.numerator)/Decimal(x.denominator):.13f}"
K=F(1,96)
for N in (1,2,4,8,12,16,24,32):
    ml=inv00_spd(jac(N,+1))/(q*q)
    mh=inv00_spd(jac(N,-1))/(p*p)
    assert mh>=ml>K and mh-ml<F(1,10**16)
    assert ml-K>F(3,512*N)/(p*p)
    print(N,fmt(ml),fmt(mh),fmt(mh-K))
print("exact slit permeability",K)
