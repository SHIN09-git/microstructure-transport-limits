from fractions import Fraction as F
def resp(s,x):
    p=1-3/(s+1)
    k=1+(s-2)*(x-1)/(x+s)
    kp=(s-2)*(s+1)/(x+s)**2
    assert p>=0
    return k,kp
R=65536
seq=[(F(1,16*256**i),F(16384*R**i)) for i in range(4)]
base=F(3,4); p0=(F(1,2)-sum(w*(1-3/(s+1)) for w,s in seq))/base
pure=1-base-sum(w for w,s in seq)
assert F(1,2)<=p0<=F(2,3) and pure>=F(1,8)
s0=3/(1-p0)-1
for i,(weight,s) in enumerate(seq,1):
    for t,sign in [(s/3,1),(3*s,-1)]:
        responses=[(w,*resp(k,t)) for w,k in seq+[(base,s0)]]+[(pure,F(1),F(0))]
        A=sum(w*v for w,v,vp in responses); Ap=sum(w*vp for w,v,vp in responses)
        B=1/sum(w/v for w,v,vp in responses); Bp=B*B*sum(w*vp/v**2 for w,v,vp in responses)
        h=2*t*(2*Ap+Bp)/(2*A+B)-1
        assert sign*h>F(1,48)
        print(i, "+" if sign>0 else "-", f"{float(h):.6f}")
W=F(1024)
assert 2*(W*(F(1,16)-F(4,255))-8)-8>=W/16
assert 2*(W*(1+F(4,255))+8)+8<=3*W
print("uniform sign margin and weight checks pass")
