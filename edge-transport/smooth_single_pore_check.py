from fractions import Fraction as F
from math import factorial, ceil, log

# These exact inequalities verify the margins of the unsmoothed first row
# to which the existence proof applies. No finite smoothing radius is tested.
a,b,r=F(".017"),F(".00538"),F(".00001")
R,s0,d=F(".49251"),F(".4761"),F(".053")
z,v,a1,p=F(".95"),F("1.4"),F(".127"),F("1.86")
pilo,pihi=F("3.1415926"),F("3.1415927")
atan=lambda q,n:sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
assert pilo<16*atan(5,20)-4*atan(239,21)<16*atan(5,21)-4*atan(239,20)<pihi
def logup(x):
    h=F(ceil(100000*log(float(x)))+1,100000)
    assert sum(h**j/factorial(j) for j in range(80))>x
    return h
B=z*a;x1=s0-(a1-a)/v;g=1-2*R;gs=2*(R-s0)
assert 0<r<b<B<a<s0<R and 2*a*a<R*R-s0*s0
assert x1>0 and x1*x1+2*a1*a1<R*R
assert max(R+2*a,x1+2*a1)**2<3*(R-d)**2
assert (R-d)**2>F(2,3)*R*R
assert F(4,3)*pilo*R**3>F(1,2)
assert F(4,3)*pihi*R**3+12*(1-2*s0)*B*B-8*pilo*d*d*(R-d/3)<F(1,2)
assert pihi*R*R+4*B*(1-2*s0)<1
D=192*g*b*b
assert D==F(".000083248725504") and D<F(1,10000)
gamma=F(99,100);n=200
assert 4*gamma**n<1
a0=g/2;u0=2*a*a;AM=a0+F(1,4)-u0
assert F(1,2)-AM>a
beta=pihi*a*a/a0+pihi/2*((1-F(4,3)*(ao:=a0-u0))*logup(AM/a0)+F(4,3)*(F(1,4)-u0))+(1-pilo/4)/(2*AM)
widegap=g-4*(b-r)/p;wideshoulder=gs-2*(B-r)
assert min(widegap,wideshoulder)>0
res=widegap/(4*b*b)+wideshoulder/(4*B*B)+(1/p+p/3+F(2,3))*logup(b/r)/b+F(5,6)*(1/b-1/B)+(1+F(2,3)*(z*v)**2)/(2*z*z*v)*(1/a-1/a1)+2*x1/(4*z*z*a1*a1)
w=6*r/5;eta=F(1,10**6)
upper=eta*beta+(1-eta)*(8*b*w-4*w*w)/g
ratio=1/(res*upper)
assert ratio>F("10.4")
print("exact sharp benchmark > 10.4;",float(ratio))
print("uniform D8 upper",D,"and rounded-section scale > .99")
print("all preceding exact geometric/energetic margins pass; smoothing is an existence proof")
