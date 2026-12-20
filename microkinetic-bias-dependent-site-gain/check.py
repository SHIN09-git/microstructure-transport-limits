from fractions import Fraction as F
from math import prod
a=[F(1),F(2),F(4),F(1,10)]; b=[0,1,3,6]; n=len(a)
p=[3,0,1,2]
apply=lambda x:[aa*(x[p[i]]-x[i]) for i,aa in enumerate(a)]
v=b[:]; cs=[]
for k in range(2*n):
    v=apply(v)
    cs.append(sum(v))
H=[[cs[i+j] for j in range(n-1)] for i in range(n-1)]
def det(X):
    if len(X)==1:return X[0][0]
    return sum((-1)**j*X[0][j]*det([v[:j]+v[j+1:] for v in X[1:]]) for j in range(len(X)))
assert det(H)!=0
e1=sum(a)
assert cs[0]==sum(a[i]*(b[p[i]]-b[i]) for i in range(n))
# Denominator polynomial: ∏(z+a)-∏a, divide by z.
P=[F(1)]
for w in a:
    R=[F(0)]*(len(P)+1)
    for i,t in enumerate(P): R[i]+=t*w; R[i+1]+=t
    P=R
assert P[0]==prod(a)
D=P[1:]
assert D[-1]==1 and D[-2]==sum(a)
# Laurent recurrence for the observable strictly proper part.
for j in range(1,4):
    assert sum(D[n-1-l]*cs[j+n-2-l] for l in range(n))==0
print("denominator order",len(D)-1,"rate trace",e1,"Hankel determinant",det(H))
print("first dispersive coefficient",cs[0],"unaffected by degree-0/1 additions")
