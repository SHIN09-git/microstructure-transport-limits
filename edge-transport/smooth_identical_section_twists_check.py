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
def lu(x):
    y=F(ceil(100000*log(float(x)))+1,100000)
    assert sum(y**j/factorial(j) for j in range(90))>x
    return y
for r,eta,q,m,target in [
    (F(".000024"),F("4e-10"),F(".2"),360,F("11.7")),
    (F(".0000289"),F("6e-10"),F(".05"),1210,F("10.7")),
]:
    N=4*m-2; ell=q*r; half_cluster=r/40
    strong_switch=[T/2-half_cluster+half_cluster*j/m for j in range(1,2*m)]
    weak_switch=[T*j/(2*m) for j in range(1,2*m)]
    assert strong_switch[m-1]==weak_switch[m-1]==T/2
    def count_pattern(sw):
        ext=[F(0),*sw,T]
        return sum(ext[j+1]-ext[j] for j in range(0,2*m,2)),sum(ext[j+1]-ext[j] for j in range(1,2*m,2))
    assert count_pattern(strong_switch)==count_pattern(weak_switch)==(T/2,T/2)
    assert min(b-a for a,b in zip(strong_switch,strong_switch[1:]))>0
    assert b-r+half_cluster<T/2 and T/(2*m)>2*ell and r+ell<b and B-r<R-s0
    lg=lu(b/r)
    res=(g-4*half_cluster-4*(b-r))/(4*b*r)+4*lg/(3*r)+4*half_cluster/(4*r*r)
    res+=(gs-2*(B-r))/(4*B*B)+2*lg/(3*b)+F(5,6)*(1/b-1/B)
    res+=F(5,6)*(1/B-1/W)+2*x1/(4*W*W)
    weak=(2*r*r/ell+F(4,3)*r+2*eta/ell)/N
    D=192*g*r*b; ratio=1/(res*weak)
    assert D<F("2e-7") and ratio>target
    print("template count",N,"marked interface",T/2,"bound on all-offset D8",float(D))
    print("finite sharp benchmark",float(ratio),"strict smooth target",float(target))
