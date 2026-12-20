from fractions import Fraction as F
from math import prod
def quad(A,b):
    a,c=A[0];d=A[1][1]
    D=a*d-c*c
    assert a>0 and D>0
    s,t=b
    return (d*s*s-2*c*s*t+a*t*t)/D
xs=(F(1,6),F(1,3),F(3,4)); w=(F(3,14),F(1,7),F(1,14)); L=F(1)
def one(om):
    A=sum(m*x/(1+om*om*x*x) for x,m in zip(xs,w))
    B=sum(m*om*x*x/(1+om*om*x*x) for x,m in zip(xs,w))
    k=sum(m*x for x,m in zip(xs,w)); mu=B/(om*A)
    C=sum(w); inv=C/A-om*om*mu
    y=(L-mu)/(L*inv-1)
    lo=A*(1+om*om*mu**2)
    hi=A*(1+om*om*(mu*(L+y)-L*y))
    assert 0<y<mu<L and lo<k<hi<A*(1+om*om*L*mu)
    return A,B,k,lo,hi
for om in (1,3,9):
    A,B,k,lo,hi=one(om)
    # decimals here are outward grid displays, determined by exact fractions
    fl=lambda x: x.numerator*10**6//x.denominator
    ce=lambda x: -fl(-x)
    print(f'omega={om}: with mass [{fl(lo)}/1e6, {ce(hi)}/1e6]; true {k}')
om=(1,3)
D=lambda x: prod(1+l*l*x*x for l in om)
v=list(sum(m*x**j/D(x) for x,m in zip(xs,w)) for j in range(6))
for i,l in enumerate(om):
    other=om[1-i]
    A,B,_,_,_=one(l)
    assert A == v[1]+other*other*v[3]
    assert B/l == v[2]+other*other*v[4]
assert sum(w)==v[0]+10*v[2]+9*v[4]
s,t=v[:3],v[3:5]
a,b,c=v[1],v[2],v[3]
lo=quad([[a,b],[b,c]],v[3:5])
u=[L*v[i]-v[i+1] for i in range(4)]
hi=L*v[4]-quad([[u[0],u[1]],[u[1],u[2]]],u[2:4])
assert lo<v[5]<hi
klo=v[1]+10*v[3]+9*lo
khi=v[1]+10*v[3]+9*hi
assert one(1)[3]<klo<one(1)[2]<khi<one(1)[4]
print(f'two frequencies and mass [{fl(klo)}/1e6, {ce(khi)}/1e6]; true {one(1)[2]}')
