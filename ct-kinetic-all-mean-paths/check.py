from fractions import Fraction as F
from math import isqrt, factorial
W,b,w,l=F(148,500),F(330,500),F(2,500),F(72,500)
A=W*b
PILO,PIHI=F(31415,10000),F(31416,10000)
def atan(x):
 t=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(16))
 return t,t+x**33/33
p,P=atan(F(1,5));q,Q=atan(F(1,239))
assert PILO<16*p-4*Q<16*P-4*q<PIHI
loga=F(3584,1000)
assert sum(loga**j/factorial(j) for j in range(26))>36
a=w/l
sx=2*b*l;sy=2*w*l;si=w*b;bv=4*w*b*l
GX=a*a*(loga+F(5,6));GY=4*a/PILO;GI=2*a
def Bbound(lo,hi):
 return (sx*min(GX,hi**2/(2*l**2))+sy*min(GY,hi**2/(2*l**2))
       +si*min(GI,hi**2/l**2)+bv*min(GY/lo,2*hi/(3*l*l)))
def cap(h2,h3):return h2*h2/(h2+h3)
small=F(1,1000)
h2c=4*A/3-F(3,2)*(b+W)*small
h3c=3*A*small
Bc=(sx+sy)*small/(2*l*l)+si*small/l**2+bv*2/(3*l*l)
early=cap(h2c,h3c)/Bc
low=early
for j in range(10,1000):
 lo,hi=F(j,10000),F(j+1,10000)
 # h2=lambda*(4A/3 - (3/2)*(b+W)*lambda)
 h2=lo*(4*A/3-F(3,2)*(b+W)*hi)
 low=min(low,cap(h2,3*A*hi*hi)/Bbound(lo,hi))
assert low>F(22,10)

def grid(stop,step):
 return [(s,min(stop,s+step)) for s in range(0,stop,step)]
# exact coordinate units of 1/1000; H2 spatial-box weights grouped by integer upper radius.
cut=1500
G={}
for x,X in grid(296,10):
 for y,Y in grid(660,15):
  A0=(X-x)*(Y-y)*(296-X)*(660-Y)
  if not A0: continue
  for z,Z in grid(cut,12):
   r2=X*X+Y*Y+Z*Z
   r=isqrt(r2)+(isqrt(r2)**2<r2)
   G[r]=G.get(r,0)+A0*(Z-z)*z*z
S=10**17
M=512
def expo(x,upper):
 a,b=x.numerator,x.denominator
 u=((b*M)*S + (b*M+a)-1)//(b*M+a) if upper else max(0,(b*M-a)*S//(b*M))
 for j in range(9):
  u=(u*u+S-1)//S if upper else u*u//S
 return u
ST=F(cut,1000)
med=None
for j in range(20,130):
 lo,hi=F(j,200),F(j+1,200)
 nsum=sum((v*expo(F(r,1000)/lo,False))//(r*r) for r,v in G.items())
 h2=F(4*nsum,10**15*S)/PIHI/hi**2
 xt=ST/hi
 tail=A*A/PILO*(1+xt)*F(expo(xt,True),S)
 lb=cap(h2,ST*h2+tail)
 ratio=lb/Bbound(lo,hi)
 med=ratio if med is None else min(med,ratio)
assert med>F(22,10)
# lambda >= 0.65 is covered by the published direct-flight bound, here repeated.
c=(W*W+b*b)/6;root=F(1043,1000)
assert root*root>1+c
lam0=F(13,20)
big=W*W*b*b/(PIHI*(1+c)**2)*F(expo(root/lam0,False),S)/((sx*GX+sy*GY+si*GI)+bv*GY/lam0)
assert big>F(22,10)
print('lambda in (0,0.001] ratio >',early.numerator*100//early.denominator,'/100')
print('lambda in [0.001,0.1] ratio >',low.numerator*100//low.denominator,'/100')
print('lambda in [0.1,0.65] ratio >',med.numerator*100//med.denominator,'/100')
print('lambda >=0.65 ratio > 22/10')
print('PASS')
