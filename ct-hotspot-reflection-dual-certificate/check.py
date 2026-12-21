from fractions import Fraction as F
from decimal import Decimal,localcontext

# Machin intervals from an even/odd number of alternating terms.
def atan_bounds(x,n):
 s=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
 t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
 return min(s,t),max(s,t)
a,b=atan_bounds(F(1,5),40),atan_bounds(F(1,239),15)
pi_lo,pi_hi=F("3.141592653589793238462643383279"),F("3.141592653589793238462643383280")
assert pi_lo < 16*a[0]-4*b[1] < 16*a[1]-4*b[0] < pi_hi
slo,shi=F("1.414213562373095048801688724209"),F("1.414213562373095048801688724210")
assert slo*slo<2<shi*shi
Klo=3+2*slo
L=(140632, 4233, -402, -1091, 148, 513, -77, -303, 47, 202, -31, -146, 22, 111, -15, -88, 10, 71, -6, -60)
H=(59326, 4237, 427, -1094, -170, 515, 98, -304, -67, 203, 51, -146, -41, 111, 36, -86, -33, 68, 32, -41)
gam=[F(8*(j//2)+(7 if j%2 else 1),2) for j in range(len(L))]
ratio=[2*g*(-1)**(j//2) for j,g in enumerate(gam)]

def score_upper(q,high):
 p=[F(x,10**5) for x in q]
 M,scale=1024,10**24
 assert 2*M+1>=2*max(gam)
 def ceil(x): return -((-x.numerator)//x.denominator)
 total=0
 for n in range(M):
  mu=2*n+1
  value=mu*sum((pi*ri/(mu*mu-gi*gi) for pi,ri,gi in zip(p,ratio,gam)),F(0))**2
  total+=ceil(value*scale)
 m=2*M+1
 tail=F(16,9)*sum(abs(pi*ri) for pi,ri in zip(p,ratio))**2*(F(1,m**3)+F(1,4*m*m))
 weight=2*(2+shi)/pi_lo**2/(1 if high else Klo)
 return (sum(gi*pi*pi for gi,pi in zip(gam,p))-2*p[0]+1+weight*(F(total,scale)+tail))

lo=-F(9999,10000)*score_upper(L,False)
hi=score_upper(H,True)
assert F(40627,100000) < lo < hi < F(40675,100000)
def show(x):
 with localcontext() as ctx:
  ctx.prec=24
  return str(Decimal(x.numerator)/Decimal(x.denominator))
print("rigorous B bounds: 0.40627 < B < 0.40675")
print("interval endpoints (display only):",show(lo),show(hi))
print("finite trial-space certificate from two conforming upper energies; no floating-point solve needed")
