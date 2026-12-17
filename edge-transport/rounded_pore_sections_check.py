from fractions import Fraction as F
from math import factorial
m=1001;a=F(1,25);al=F(3,500);B=F(39,1000);R=F(493,1000);s0=F(489,1000)
g=1-2*R;gg=1-2*s0;r=F(1,10**10);eta=F(1,10**6)
b=al/m
assert m%2==1 and 0<b<B/m<a/m and 2*a*a<R*R-s0*s0 and R-s0>b-r
pilo=F("3.1415926");pihi=F("3.1415927")
atan=lambda q,n:sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
assert pilo<16*atan(5,20)-4*atan(239,21)<16*atan(5,21)-4*atan(239,20)<pihi
assert F(4,3)*pilo*R**3>F(1,2)
d=F(1,50)
assert F(4,3)*pihi*R**3+12*gg*al*al-8*pilo*d*d*(R-d/3)<F(1,2)
assert (R-d)**2>F(2,3)*R**2 and (s0+2*a)**2<3*(R-d)**2
assert pihi*R*R + 4*al*gg < 1
D=192*g*al*al
assert D==F(1512,15625000) and D<F(1,10000)
ao=F(1,2)-R;u0=2*a*a;AM=ao+F(1,4)-u0
assert F(1,2)-AM>a
def logup(x,h):
    assert sum(h**j/factorial(j) for j in range(75))>x,(x,h)
    return h
beta=pihi*a*a/ao+pihi/2*((1-F(4,3)*(ao-u0))*logup(AM/ao,F("3.590637"))+F(4,3)*(F(1,4)-u0))+(1-pilo/4)/(2*AM)
L=logup(b/r,F("11.001101"))
print("D8 exact uniform upper",D,float(D),"beta upper",float(beta))
for p,w,out in ((F(1),r,F(4093,10)),(F(4,5),F(6,5)*r,F(2026,5))):
    assert (b-r)/p<g/4
    q=m*m*(8*b*w-4*w*w)
    Res=gg/(4*al*al)+(1/p+p/3+F(2,3))*L/(al*m)+F(5,6)/m*(1/al-1/B)+1/(4*B*B)
    weak=eta*beta+(1-eta)*q/(2*ao)
    ratio=1/(Res*weak)
    assert ratio>out,(float(ratio),out)
    print(f"p={p}: exact ratio {ratio} = {float(ratio):.12f}")
# If (|y|, |z|) belongs to the old plus section, its gamma-scaled
# point is in the rounded section. Here each axis cap costs at most
# gamma^200, and the rounded cross criterion costs at most 2 gamma^200.
gamma=F(99,100)
assert 4*gamma**200<1
Bratio=gamma**2*ratio
assert Bratio>397
# The finite minimum-cut area itself has a certified interval.
H=m*m*(8*b*r-4*r*r)
assert gamma**2*H>0
print('rounded independent ratio lower',float(Bratio),'>397')
print('rounded exact high cut interval',float(gamma**2*H),float(H))
