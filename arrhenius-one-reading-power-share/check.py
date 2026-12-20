from fractions import Fraction as F
def power_range(x,f,K):
    a,b=sorted((F(1),x))
    L=x+(1-x)*f
    m=x/K
    rlo=1/b+(b-m)**2/(b*m*(b-L))
    rhi=1/a-(m-a)**2/(a*m*(L-a))
    assert rlo<=rhi and a<=m<=b
    ca=m*(L-a)/(m-a)
    cb=m*(b-L)/(b-m)
    for lo,hi,R in [(a,ca,rhi),(cb,b,rlo)]:
        p=(hi-m)/(hi-lo)
        assert 0<=p<=1
        assert p*lo+(1-p)*hi==m
        assert p*lo**2+(1-p)*hi**2==L*m
        assert p/lo+(1-p)/hi==R
    return sorted(((x*rlo-1)/(x-1),(x*rhi-1)/(x-1)))
f=F(1,20); x=F(30)
for K,which in [(F(3,2),-1),(F(2),0),(F(12,5),1)]:
    lo,hi=power_range(x,f,K)
    assert (-1 if hi<F(1,2) else 1 if lo>F(1,2) else 0)==which
    print(K,lo,hi)
assert power_range(x,f,F(12,5))[0]==F(490,841)
assert power_range(x,f,F(3,2))[1]<F(32224,100000)
# Phase swap maps x -> 1/x, f -> 1-f, K -> K/x, w -> 1-w.
lo,hi=power_range(x,f,F(2))
slo,shi=power_range(1/x,1-f,F(2)/x)
assert (slo,shi)==(1-hi,1-lo)
print("both contrast signs and exact spectral bounds verified")
