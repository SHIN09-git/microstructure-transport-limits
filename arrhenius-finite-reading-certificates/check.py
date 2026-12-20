from fractions import Fraction as F
def add(*p):
    return [sum((q[i] if i<len(q) else 0 for q in p),F(0)) for i in range(max(map(len,p)))]
def mul(p,q):
    r=[F(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):r[i+j]+=x*y
    return r
def times(a,p):return [a*x for x in p]
def eq(p,q):assert not any(add(p,times(-1,q)))
L=[30,-29]; W=[5,-4]; t=[0,1]
Q=mul(L,W); tQ=mul(t,Q); K0=times(30,W); K1=times(5,L)
c=F(571,580)
p=mul(t,mul([-c,1],[-c,1]))
H=add(times(F(10000,841),mul(t,[-c,1])),times(F(616,841),t))
eq(p,add(times(F(183,67280),Q),times(F(1,116),tQ),
         times(F(1,10000),K0),times(-F(5929,2102500),K1)))
eq(H,add(times(F(2500,24389),Q),times(F(1116,21025),K0),
         times(-F(94864,609725),K1)))
eq(add(mul(t,W),times(-1,mul(H,L))),times(F(10000,29),p))
coeff=F(5929,2102500); kstar=F(183,154)
assert F(183,67280)+F(1,116)*F(1,20)+2*F(1,10000)==coeff*kstar
assert 15*(F(2500,24389)+2*F(1116,21025)-F(94864,609725)*kstar)==F(300,841)
C=15*(F(94864,609725)+F(10000,29)*coeff)
assert C==F(71148,4205)
upper=F(300,841)+C/1000
assert upper<F(374,1000)
print("nonnegative cubic, Hermite remainder, and data expansions verified")
print("power fraction interval",F(300,841),upper)
