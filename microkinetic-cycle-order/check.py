from fractions import Fraction as F
A=[F(2),F(3),F(5),F(7)]
b=[0,1,3,4]
c=F(13,5); n=len(A)
p=[3,0,1,2]
q=[2,3,1,0]
assert sorted(p)==list(range(n))
for s in (F(1),F(2),F(3)):
    rates=[a*s**k for a,k in zip(A,b)]
    gainrates=[c*a for a in rates]
    I=c*n/sum(1/a for a in rates)
    assert 1/I==sum(1/a for a in gainrates)/n
    P=sum(rates[i]*(b[p[i]]-b[i]) for i in range(n))
    Q=sum(rates[i]*(b[q[i]]-b[i]) for i in range(n))
    print(s,I,P,Q)
coeff=[A[i]*(b[p[i]]-b[i]) for i in range(n)]
v=[cc/(c*a) for cc,a in zip(coeff,A)]
gain=-2*sum(u*w for u,w in zip(b,v))/sum(w*w for w in v)
assert gain==c
pred=[b.index(u+gain*w) for u,w in zip(b,v)]
assert pred==p
print("gain",gain,"predecessors",pred)
