from fractions import Fraction as F
def add(p,q):return (p[0]+q[0],p[1]+q[1])
def mul(p,q):return (p[0]*q[0]+5*p[1]*q[1],p[0]*q[1]+p[1]*q[0])
z=(F(0),F(0)); one=(F(1),F(0)); phi=(F(1,2),F(1,2)); mp=(-phi[0],-phi[1])
mone=(-one[0],-one[1])
V=[(z,one,phi),(z,one,mp),(one,phi,z),(one,mp,z),(phi,z,one),(phi,z,mone)]
def dot(a,b):
    p=z
    for x,y in zip(a,b):p=add(p,mul(x,y))
    return p
L=dot(V[0],V[0]);assert all(dot(n,n)==L for n in V)
for i in range(6):
    for j in range(i):
        b=dot(V[i],V[j])
        assert mul(b,b)==tuple(t/5 for t in mul(L,L))
assert F(6)*(1-F(1,3))/5==F(4,5)
assert F(4,5)+6*F(1,5)==2
assert F(3)*(1-F(1,2))/2==F(3,4)
for d in [2,3,4]:
    t=F(1,10000)
    near=d*t/(1+(d-1)*t)
    gap=F(1,4*d*d)
    assert near<gap
    print(d,"invisible-direction gap",gap)
print("icosahedral projector Gram and conditioning verified")
