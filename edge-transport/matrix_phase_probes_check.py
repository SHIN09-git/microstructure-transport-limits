#!/usr/bin/env python3
from fractions import Fraction as F

def mat(a):return [[F(x) for x in row] for row in a]
def add(A,B):return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def sc(s,A):return [[s*x for x in a] for a in A]
def mul(A,B):return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
def mv(A,v):return [sum(x*y for x,y in zip(a,v)) for a in A]
def outer(v,w):return [[x*y for y in w] for x in v]
def dot(v,w):return sum(x*y for x,y in zip(v,w))
def psd(A):
    from itertools import combinations
    assert A[0][2]==A[1][2]==A[2][0]==A[2][1]==0
    return all(A[i][i]>=0 for i in range(3)) and A[0][0]*A[1][1]-A[0][1]**2>=0
def sub(A,B):return add(A,sc(-1,B))
A0=mat([[100,0,0],[0,2,0],[0,0,10]])
CA=mat([[100,1,0],[1,2,0],[0,0,10]])
CB=mat([[95,'-1/2',0],['-1/2','21/10',0],[0,0,11]])
β=F(1,10);d=[1,1,0]
assert mul(CA,CB)!=mul(CB,CA) and not psd(sub(CA,CB)) and not psd(sub(CB,CA))
for C in (CA,CB):
    assert psd(sub(C,sc(1-β,A0))) and psd(sub(sc(1+β,A0),C))
Cmean=sc(F(1,2),add(CA,CB)); Cdiff=sc(F(1,2),sub(CA,CB))
t=dot(d,mv(sub(Cmean,A0),d))/(β*dot(d,mv(A0,d)))
Z=sc(1/(β**2*dot(d,mv(A0,d))),outer(mv(Cdiff,d),mv(Cdiff,d)))
pred=sub(Cmean,sc(β**2/(1+β*t),Z))
row=mat([[0]*3]*3); s=F(0); v=mat([[0]*3])[0]
for C in (CA,CB):
    Cd=mv(C,d); a=dot(d,Cd)
    row=add(row,sc(F(1,2),sub(C,sc(1/a,outer(Cd,Cd)))))
    s+=F(1,2)/a
    v=[x+F(1,2)*y/a for x,y in zip(v,Cd)]
direct=add(row,sc(1/s,outer(v,v)))
assert direct==pred and not psd(sub(CA,CB)) and psd(Z)
T3=lambda x:4*x**3-3*x
theta=1/abs(T3(-1/β))
g=1/(1+β*t)
p=(1-T3(t)/T3(-1/β))*g
assert (1-theta)*g<=p<=(1+theta)*g
assert psd(sub(sc(p/(1-theta),Z),sc(g,Z)))
assert psd(sub(sc(g,Z),sc(p/(1+theta),Z)))
print('relative beta',β,'noncommuting phases PASS', 'single spectral atom',t,'exact theta',theta)
print('normal-(1,1,0) exact tensor')
for a in pred:print(*(str(x) for x in a))
