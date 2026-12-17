from fractions import Fraction as F
from math import factorial, ceil, log
pilo=F("3.1415926");pihi=F("3.1415927")
atan=lambda q,n:sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
assert pilo<16*atan(5,20)-4*atan(239,21)<16*atan(5,21)-4*atan(239,20)<pihi
# The float merely proposes 10^-5-nearby rational ceilings. They are accepted
# only after the following strict rational lower Taylor bounds on exp.
def logup(x):
    h=F(ceil(100000*log(float(x)))+1,100000)
    assert h>0 and sum(h**j/factorial(j) for j in range(80))>x
    return h
# m r R a zeta v a1 s0 p alpha minimum-target
rows=[
(1,".00001",".49251",".017",".95","1.4",".127",".4761","1.86",".00538","10.4"),
(3,".00001",".49255",".061",".942",".55",".307",".4720","1.36",".00580","12.0"),
(1,".000005",".49257",".0254",".902",".84",".202",".4674","1.74",".00578","16.4"),
(5,".000001",".49253",".0421",".967","1.215",".198",".4821","1.80",".00561","64.8"),
]
for m,*row in rows:
    r,R,a,z,v,a1,s0,p,alpha,target=map(F,row)
    eta=F(1,10**6);d=F(".053")
    g=1-2*R;gs=2*(R-s0);B=z*a;b=alpha/m;w=6*r/5
    x1=s0-(a1-a)/v
    assert m%2==1 and 0<w<b<B/m<a/m and 0<x1<s0<R<F(1,2)
    assert a<a1 and 2*a*a<R*R-s0*s0 and x1*x1+2*a1*a1<R*R
    assert max(R+2*a,x1+2*a1)**2<3*(R-d)**2
    assert (R-d)**2>F(2,3)*R*R
    assert F(4,3)*pilo*R**3>F(1,2)
    assert F(4,3)*pihi*R**3+12*(1-2*s0)*B*B-8*pilo*d*d*(R-d/3)<F(1,2)
    assert pihi*R*R + 4*B*(1-2*s0)<1
    assert p>=F(1,5)
    widegap=g-4*(b-r)/p
    wideshoulder=gs-2*(B/m-r)
    assert min(widegap,wideshoulder)>0
    D=192*g*alpha*alpha
    assert D<F(1,10000)
    a0=g/2;u0=2*a*a;AM=a0+F(1,4)-u0
    assert F(1,2)-AM>a and 0<u0<F(1,4) and 1-F(4,3)*(a0-u0)>0
    beta=pihi*a*a/a0+pihi/2*((1-F(4,3)*(a0-u0))*logup(AM/a0)+F(4,3)*(F(1,4)-u0))+(1-pilo/4)/(2*AM)
    factor=1+2*v*v*(1-F(1,m))**2+F(2,3)*(z*v/m)**2
    res=widegap/(4*alpha*alpha)+wideshoulder/(4*B*B)+(1/p+p/3+F(2,3))*logup(b/r)/(alpha*m)+F(5,6)/m*(1/alpha-1/B)+factor/(2*z*z*v)*(1/a-1/a1)+2*x1/(4*z*z*a1*a1)
    U=eta*beta+(1-eta)*m*m*(8*b*w-4*w*w)/g
    ratio=1/(res*U)
    assert ratio>target,(m,r,float(ratio),target)
    print(f'{m*m:3d} pores r={r}; D8 <= {float(D):.10g}; exact comparison > {target} ({float(ratio):.10f})')
