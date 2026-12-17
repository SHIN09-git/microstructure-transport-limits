from fractions import Fraction as F
from math import factorial,ceil,log
pi0,pi1=F("3.1415926"),F("3.1415927")
atan=lambda q,n:sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
assert pi0<16*atan(5,20)-4*atan(239,21)<16*atan(5,21)-4*atan(239,20)<pi1
def lu(x):
    u=F(ceil(100000*log(float(x)))+1,100000)
    assert u>0 and sum(u**j/factorial(j) for j in range(120))>x
    return u
# m, eta, r, R, a, zeta, s0, v, a1, wide by, variable max bz, w, p, l1,l2,target
data=[
(1,".00004",".000003",".49429",".0391",".956",".45655",".985",".1895",".0307",".01215",".00208","2.015",".000808",".000670","10.4"),
(3,".00005",".000009",".49451",".02743",".9614",".48459",".969",".2439",".00785",".00480",".000936","1.754",".000407",".000328","10.4"),
(5,".0001",".0000006",".49675",".0341",".9802",".48955","1.287",".147",".00648",".00281",".000660","1.298",".000155",".000118","10.8"),
(9,".000125","1/3000000",".49599",".03477",".981",".49160",".838",".2789",".00341",".00132",".0003184","1.223",".000079",".000060","10.6"),
(101,".0002","1/101000000",".49761",".05084",".9877",".49185",".704",".19170",".0002104",".0003448",".0000580","1.692",".0000528",".0000439","10.05"),
]
for m,*row in data:
    eta,r,R,a,z,s0,v,a1,by,bz,w,p,l1,l2,target=map(F,row)
    delta=F(".001");d=F(".053");T=F(1,2)-R;g=2*T;gs=2*(R-s0);B=z*a;cap=B/m
    x1=s0-(a1-a)/v;L=(w-r)/p
    J=w*T-(w-r)**2/(2*p)
    h=(bz*T-J-((bz-r)*l1+(bz-w)*l2)/2)/(bz-r)
    assert m%2 and 0<r<w<min(by,bz) and (1+delta)*max(by,bz)<cap<a/m
    assert L<h<h+l1<T-l2 and cap-w<R-s0 and a<s0<R and a<a1 and 0<x1<s0
    assert s0*s0+2*a*a<R*R and x1*x1+2*a1*a1<R*R
    assert max(R+2*a,x1+2*a1)**2<3*(R-d)**2 and (R-d)**2>F(2,3)*R*R
    assert F(4,3)*pi0*R**3>F(1,2)
    assert F(4,3)*pi1*R**3+12*(1-2*s0)*B*B-8*pi0*d*d*(R-d/3)<F(1,2)
    assert pi1*R*R+4*B*(1-2*s0)<1
    assert bz*T-(bz-r)*h-((bz-r)*l1+(bz-w)*l2)/2==J
    C=h+(w-r)*l1/(bz-r)
    pos=(L/2+(h-L)+(C-h)/2)*(w-r)
    neg=(h+l1-C)*(bz-w)/2+(T-l2-(h+l1))*(bz-w)+l2*(bz-w)/2
    assert pos==neg and pos>0
    D=384*m*m*by*(pos+delta*J)
    assert D<F(".0001")
    u0=2*a*a;AM=h+F(1,4)-u0
    assert F(1,2)-AM>a and h<T and 1-F(4,3)*(h-u0)>0
    beta=pi1*a*a/h+pi1/2*((1-F(4,3)*(h-u0))*lu(AM/h)+F(4,3)*(F(1,4)-u0))+(1-pi0/4)/(2*AM)
    Rsum=((g-2*L)/(4*by*w)+(1+p*p/3)/(2*by*p)*lu(w/r)+(gs-2*(cap-w))/(4*cap*cap)+2/(3*by)*lu(by/w)+F(5,6)*(1/by-1/cap))/m**2
    Rsum+=(1+2*v*v*(1-F(1,m))**2+F(2,3)*(z*v/m)**2)/(2*z*z*v)*(1/a-1/a1)+2*x1/(4*z*z*a1*a1)
    weak=eta*beta+(1-eta)*4*m*m*by*(1+delta)*r/(2*h)
    ratio=(1-delta)**2/(Rsum*weak)
    assert ratio>target,(m,float(ratio),target)
    print(f"{m*m} pores, contrast {1/eta}, r {r}: exact lower {float(ratio):.10f} > {target}, D8 <= {float(D):.12g}")
