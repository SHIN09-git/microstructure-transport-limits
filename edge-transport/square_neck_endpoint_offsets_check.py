from fractions import Fraction as F
from math import factorial, ceil, log
R,r,a,z,s0,v,a1,b,w,p,d = map(F,[".49239",".00013",".0253",".966",".46960","1.501",".177",".00989",".0028","1.127",".053"])
S=F(6); l1=(b-r)/S; l2=(b-w)/S
eta=F(1,10**6); T=F(1,2)-R;g=2*T;gs=2*(R-s0);B=z*a
x1=s0-(a1-a)/v;L=(w-r)/p
h=(b*T-(w*T-(w-r)**2/(2*p))-((b-r)*l1+(b-w)*l2)/2)/(b-r)
assert 0<r<w<b<B<a<s0<R and a<a1 and 0<x1<s0
assert r<=l1 and r<=l2 and r<=L and h+l1+r<T-l2 and L<h
assert B-w+r < R-s0 and s0*s0+2*a*a<R*R and x1*x1+2*a1*a1<R*R
assert max(R+2*a,x1+2*a1)**2<3*(R-d)**2 and (R-d)**2>F(2,3)*R*R
pilo=F("3.1415926");pihi=F("3.1415927")
atan=lambda q,n:sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
assert pilo<16*atan(5,20)-4*atan(239,21)<16*atan(5,21)-4*atan(239,20)<pihi
assert F(4,3)*pilo*R**3>F(1,2)
assert F(4,3)*pihi*R**3+12*(1-2*s0)*B*B-8*pilo*d*d*(R-d/3)<F(1,2)
assert pihi*R*R+4*B*(1-2*s0)<1
assert w*T-(w-r)**2/(2*p)==b*T-(b-r)*h-((b-r)*l1+(b-w)*l2)/2
C=h+(w-r)*l1/(b-r)
sq=lambda l,u,v:l*(u*u+u*v+v*v)/3
P=sq(L,r,w)-L*r*r+(h-L)*(w*w-r*r)+(C-h)*w*w-sq(C-h,r,w)
M=sq(h+l1-C,w,b)-(h+l1-C)*w*w+(T-l2-(h+l1))*(b*b-w*w)+sq(l2,b,w)-l2*w*w
IA=sq(L,r,w)+(T-L)*w*w
IB=h*r*r+sq(l1,r,b)+(T-l2-h-l1)*b*b+sq(l2,b,w)
assert IA-IB==P-M and min(P,M)>0
D=384*max(P,M)
assert D<F(".0001")
def logup(x):
    u=F(ceil(100000*log(float(x)))+1,100000)
    assert u>0 and sum(u**j/factorial(j) for j in range(80))>x
    return u
res=(g-2*L)/(4*w*w)+(1+F(2,3)*p*p)/(2*p)*(1/r-1/w)+(gs-2*(B-w))/(4*B*B)+F(5,6)*(1/w-1/B)+(1+F(2,3)*(z*v)**2)/(2*z*z*v)*(1/a-1/a1)+2*x1/(4*a1*a1*z*z)
def bounds(delta):
    cap=(1+delta)*b
    u0=2*cap**2;AM=h+F(1,4)-u0
    assert 0<u0<F(1,4) and F(1,2)-AM>a and h+max(2*B*B-u0,0)<T
    assert 1-F(4,3)*(h-u0)>0
    beta=pihi*cap*cap/h+pihi/2*((1-F(4,3)*(h-u0))*logup(AM/h)+F(4,3)*(F(1,4)-u0))+(1-pilo/4)/(2*AM)
    weak=eta*beta+(1-eta)*4*((1+delta)*r)**2/(2*h)
    return (1-delta)**2/(res*weak)
# The center profile may turn independently near the two actual ends.
eps=F(".00010");eps0=F(".00004"); kappa=F(".075"); delta=F(".003"); l_sh=F(".0014")
assert eps0<eps<r and max(w+l_sh,z*a1)+eps<x1
assert (R-l_sh)**2+2*(B+eps)**2<R*R
assert s0**2+2*(a+eps)**2<R*R and x1**2+2*(a1+eps)**2<R*R
assert max(R+2*(a+eps),x1+2*(a1+eps))**2<3*(R-d)**2
assert pihi*R*R+4*(B+eps)*(1-2*s0)<1 and eps/(s0-x1)<kappa
assert l_sh<R-s0 and w+l_sh<B
# Feasibility of full independently chosen seam/end shifts in nominal profiles.
# Stay at the seam center until B first starts to open, then interpolate to the
# requested end center with worst per-coordinate slope below kappa.
assert (eps+eps0)/(T-h)<kappa<S and S*l1>eps+eps0 and w-r>eps+eps0
assert h>L and p<S and w-r>2*eps
# Star-shaped chart joining each displaced tube to the unchanged sphere.
assert 3*eps<w and 0<R-r/4<R
x0=s0-F(".002")
assert R*R-x0*x0<F(".17")**2 and 2*(R*R-x0*x0)<F(".23")**2
assert F(".73")**2<3*(R-d)**2 and F(".21")<x0
# When the spherical section is smaller than the displacement, it is safely
# inside the shifted square: in that near-exit strip the slope-one shoulder
# has width >= w, and the sphere ends before the free true gap.
M1=w*T-(w-r)**2/(2*p); S1=w*l_sh+l_sh*l_sh/2
DB=D+384*((1+delta)**2-1)*(IA+IB)+768*eps*(M1+2*S1)
assert DB<F(".0001")
cap=(1+delta)*b+eps
u0=2*cap**2;AM=h+F(1,4)-u0
assert 0<u0<F(1,4) and F(1,2)-AM>a+eps and h+max(2*(B+eps)**2-u0,0)<T
assert 1-F(4,3)*(h-u0)>0
beta=pihi*cap*cap/h+pihi/2*((1-F(4,3)*(h-u0))*logup(AM/h)+F(4,3)*(F(1,4)-u0))+(1-pilo/4)/(2*AM)
weak=eta*beta+(1-eta)*4*((1+delta)*r)**2/(2*h)
ratio=(1-delta)**2/((1+2*kappa*kappa)*res*weak)
assert ratio>F("10.05")
print("independent end shifts",eps,"seam shift",eps0,"per-coordinate center slope",kappa)
print("weak plateau half-length",float(h),"nominal weak width slope bound",S)
print("r=",r,"comparison ratio",float(ratio),"joint D8 bound",float(DB))
