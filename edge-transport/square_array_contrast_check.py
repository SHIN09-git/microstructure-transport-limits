from fractions import Fraction as F
from math import factorial, ceil, log
pilo,pihi=F("3.1415926"),F("3.1415927")
atan=lambda q,n:sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
assert pilo<16*atan(5,20)-4*atan(239,21)<16*atan(5,21)-4*atan(239,20)<pihi
def logup(x):
    u=F(ceil(100000*log(float(x)))+1,100000)
    assert u>0 and sum(u**j/factorial(j) for j in range(80))>x
    return u
# m eta, r, R, a, zeta, s0, v, a1, b, w, p, l1, l2, target.
rows=[
(5,".00001",".00008",".49390",".0262",".976",".48795",".794",".2125",".00226",".00105",".878",".000234",".000130","10.1"),
(7,".000015",".000057",".49401",".0223",".970",".49060","1",".2183",".00165",".000695",".940",".000211",".000127","10.1"),
(15,".00003",".0000266",".49592",".028",".929",".49360",".75",".178",".000935",".000394","1.12",".000063",".0000376","10.1"),
(101,".00008",".00000396",".497685",".0323",".982",".49460",".528",".168",".000187",".0000721","1.03",".0000154",".00000969","10.3"),
(251,".0001",".000000796",".49830",".03132",".998",".49524",".846",".1987",".0000787",".0000318","1.253",".0000126",".0000076","10.1"),
]
sq=lambda l,u,v:l*(u*u+u*v+v*v)/3
for m,*row in rows:
    eta,r,R,a,z,s0,v,a1,b,w,p,l1,l2,target=map(F,row)
    d=F(".053");T=F(1,2)-R;g=2*T;gs=2*(R-s0);B=z*a
    x1=s0-(a1-a)/v;L=(w-r)/p
    h=(b*T-(w*T-(w-r)**2/(2*p))-((b-r)*l1+(b-w)*l2)/2)/(b-r)
    assert m%2==1 and 0<r<w<b<B/m<a/m and a<s0<R and a<a1 and 0<x1<s0
    assert r<=l1 and r<=l2 and r<=L and h+l1+r<T-l2 and L<h
    assert B/m-w < R-s0 and s0*s0+2*a*a<R*R and x1*x1+2*a1*a1<R*R
    assert max(R+2*a,x1+2*a1)**2<3*(R-d)**2 and (R-d)**2>F(2,3)*R*R
    assert F(4,3)*pilo*R**3>F(1,2)
    assert F(4,3)*pihi*R**3+12*(1-2*s0)*B*B-8*pilo*d*d*(R-d/3)<F(1,2)
    assert pihi*R*R+4*B*(1-2*s0)<1
    assert w*T-(w-r)**2/(2*p)==b*T-(b-r)*h-((b-r)*l1+(b-w)*l2)/2
    C=h+(w-r)*l1/(b-r)
    P=sq(L,r,w)-L*r*r+(h-L)*(w*w-r*r)+(C-h)*w*w-sq(C-h,r,w)
    M=sq(h+l1-C,w,b)-(h+l1-C)*w*w+(T-l2-(h+l1))*(b*b-w*w)+sq(l2,b,w)-l2*w*w
    IA=sq(L,r,w)+(T-L)*w*w
    IB=h*r*r+sq(l1,r,b)+(T-l2-h-l1)*b*b+sq(l2,b,w)
    assert IA-IB==P-M and min(P,M)>0
    # A lower comparison uses this scaled current only when δ>0; profiles
    # synchronized within each axial family preserve the shadow area proof.
    delta=F(".001")
    assert (1+delta)*b<B/m
    D=384*m*m*(max(P,M)+((1+delta)**2-1)*(IA+IB))
    assert D<F(".0001")
    u0=2*a*a;AM=h+F(1,4)-u0
    assert 0<u0<F(1,4) and F(1,2)-AM>a and h<T
    beta=pihi*a*a/h+pihi/2*((1-F(4,3)*(h-u0))*logup(AM/h)+F(4,3)*(F(1,4)-u0))+(1-pilo/4)/(2*AM)
    cap=B/m
    res=((g-2*L)/(4*w*w)+(1+F(2,3)*p*p)/(2*p)*(1/r-1/w)+(gs-2*(cap-w))/(4*cap**2)+F(5,6)*(1/w-1/cap))/m**2
    res+=(1+2*v*v*(1-F(1,m))**2+F(2,3)*(z*v/m)**2)/(2*z*z*v)*(1/a-1/a1)+2*x1/(4*a1*a1*z*z)
    Q=4*m*m*((1+delta)*r)**2/(2*h)
    weak=eta*beta+(1-eta)*Q
    ratio=(1-delta)**2/(res*weak)
    assert ratio>target, (m,ratio,float(ratio))
    print(f"m={m}, r={r}, contrast={1/eta}: D8 <= {float(D):.10g}, comparison {float(ratio):.10f} > {target}")
