from fractions import Fraction as F
from math import prod
N=6; A=F(1,4); B=F(1)
nodes=[A+i*(B-A)/(N+1) for i in range(N+2)]
weights=[1/prod(t-u for u in nodes if u!=t) for t in nodes]
assert all(sum(w*t**m for w,t in zip(weights,nodes))==0 for m in range(N+1))
W=sum(w for w in weights if w>0)
q=(B-A)/(B+A)
for s in map(F,('0','1/1000','1/10','1','10','1000')):
    d=abs(sum(w*t/(t+s) for w,t in zip(weights,nodes))/W)
    assert d<=2*q**(N+1)/(1-q)
print('two disjoint 4-atom measures: seven moments canceled, uniform band envelope sampled at six exact frequencies')
print('freely selectable fixed band: inverse-log lower; integer grid comparison has additional log-log')
