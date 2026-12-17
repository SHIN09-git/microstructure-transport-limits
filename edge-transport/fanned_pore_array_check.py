from fractions import Fraction as F
from math import factorial
m=1001;a=F(1,25);al=F(11,1000);r=F(1,10**11);b=al/m
R=F(249,500);s0=F(989,2000);g=1-2*R;gs=2*(R-s0);d=F(1,20)
Z=F(39,40);beta0=Z*a;wcore=beta0/m
v=F(3,4);a1=F(11,50);x1=s0-(a1-a)/v
assert 0<r<b<wcore<a/m and (b-r)/F(4,5)<g/4 and wcore-r<R-s0
assert s0*s0+2*a*a<R*R and x1*x1+2*a1*a1<R*R
assert max(s0+2*a,x1+2*a1)**2<3*(R-d)**2
pi0=F("3.1415926");pi1=F("3.1415927")
atan=lambda q,n:sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
assert pi0<16*atan(5,20)-4*atan(239,21)<16*atan(5,21)-4*atan(239,20)<pi1
assert F(4,3)*pi0*R**3>F(1,2)
assert F(4,3)*pi1*R**3+12*(1-2*s0)*beta0**2-8*pi0*d*d*(R-d/3)<F(1,2)
assert (R-d)**2>F(2,3)*R**2
assert pi1*R**2+4*beta0*(g+gs)<1
D=192*g*al*al
assert D<F(1,10000)
print("D8 envelope",D,float(D),"and core clearance inequalities exact")
a0=F(1,2)-R;u0=2*a*a;Ast=a0+F(1,4)-u0
assert F(1,2)-Ast>a and g==2*a0
def logup(x,L):
    h=F(L)
    assert sum(h**i/factorial(i) for i in range(80))>x,(x,h)
    return h
beta=pi1*a*a/a0+pi1/2*((1-F(4,3)*(a0-u0))*logup(Ast/a0,"4.824") + F(4,3)*(F(1,4)-u0))+(1-pi0/4)/(2*Ast)
p=F(4,5)
ell=logup(b/r,"13.911")
RR=g/(4*al*al)+gs/(4*beta0*beta0)+(1/p+p/3+F(2,3))/(al*m)*ell+F(5,6)/m*(1/al-1/beta0)+(1+2*v*v+2*(Z*v/m)**2/3)/(2*Z*Z*v)*(1/a-1/a1)+1/(4*Z*Z*a1*a1)
w=F(6,5)*r;Q=m*m*(8*b*w-4*w*w)
eta=F(1,10**6)
weak=eta*beta+(1-eta)*Q/g
q=1/(RR*weak)
assert q>1800
print("normalized strong reciprocal upper %.12f; weak potential upper %.12g"%(float(RR),float(weak)))
print("exact robust ratio >1800; rational",q,"decimal %.12f"%float(q))
