from fractions import Fraction as F
from math import factorial,ceil,log
R,s0,b,B,W,d=map(F,[".493",".489",".0025",".0035",".1",".02"])
T=F(1,2)-R;g=2*T;gs=2*(R-s0);x1=s0-(W-B)
assert B<W and x1>0
assert s0*s0+2*B*B<R*R and x1*x1+2*W*W<R*R
assert max(R+2*B,x1+2*W)**2<3*(R-d)**2 and (R-d)**2>F(2,3)*R*R
pilo,pihi=F("3.1415926"),F("3.1415927")
atan=lambda q,n:sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
assert pilo<16*atan(5,20)-4*atan(239,21)<16*atan(5,21)-4*atan(239,20)<pihi
assert F(4,3)*pilo*R**3>F(1,2)
assert F(4,3)*pihi*R**3+12*(1-2*s0)*B*B-8*pilo*d*d*(R-d/3)<F(1,2)
assert pihi*R*R+4*B*(1-2*s0)<1
def lu(x):
    y=F(ceil(100000*log(float(x)))+1,100000)
    assert sum(y**j/factorial(j) for j in range(90))>x
    return y
for r,eta,q,m,target in [
    (F(".000024"),F("4e-10"),F(".2"),360,F("11.7")),
    (F(".0000289"),F("6e-10"),F(".05"),1210,F("10.7")),
]:
    N=4*m-2; ell=q*r; half_cluster=r/40
    assert 0<r<b<B and b-r+half_cluster<T/2 and T/(2*m)>2*ell and r+ell<b
    assert B-r<R-s0
    L=lu(b/r)
    res=(g-4*half_cluster-4*(b-r))/(4*b*r)+4*L/(3*r)+4*half_cluster/(4*r*r)
    res+=(gs-2*(B-r))/(4*B*B)+2*L/(3*b)+F(5,6)*(1/b-1/B)
    res+=F(5,6)*(1/B-1/W)+2*x1/(4*W*W)
    step_high=2*r*r/ell+F(4,3)*r
    step_low=2*eta/ell
    weak=(step_high+step_low)/N
    ratio=1/(res*weak)
    D=192*g*r*(b-r)
    assert ratio>target and D<F("2e-7")
    print("equal switch counts",N,"contrast",1/eta,"r",r,"q",q)
    print("exact all-direction comparison",float(ratio),"D8",float(D),"high cut",4*r*r)
