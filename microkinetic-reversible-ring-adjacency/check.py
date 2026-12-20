from fractions import Fraction as F
from math import prod
A=[F(2),F(3),F(5),F(7)]; beta=[1,2,4,8]; b=[F(1),F(2),F(3),F(5)]
n=len(b); o=list(range(n)); rev=[0,3,2,1]
br=[b[(i+1)%n] for i in range(n)]
assert len({sum(beta[j] for j in range(n) if k>>j&1) for k in range(1<<n)})==1<<n
def trees(o,a,b):
    T=[F(0)]*n
    supports={}
    for i,r in enumerate(o):
        for k in range(n):
            S=frozenset(o[(i-j)%n] for j in range(1,k+1))
            B=prod(b[j] for j in o if j not in S and j!=r)
            T[r]+=prod(a[j] for j in S)*B
            supports[S]=supports.get(S,0)+B
    return T,supports
for v in [F(1),F(2),F(3)]:
    a=[x*v**t for x,t in zip(A,beta)]
    T,S=trees(o,a,b); U,R=trees(rev,a,br)
    assert S==R and sum(T)==sum(U)
    K=prod(a)-prod(b)
    for i in o:
        j=(i+1)%n
        assert a[i]*T[i]-b[j]*T[j]==K
        assert S[frozenset(set(o)-{i,j})]==b[j]
    H=sum(t*c*y for t,c,y in zip(beta,a,T))/(n*K)
    G=sum(t*c*y for t,c,y in zip(beta,a,U))/(n*K)
    assert H!=G
    print(v,n*K/sum(T),H,G)
print("ring support, exact reversal, and direct AC distinction verified")
