#!/usr/bin/env python3
"""Rational envelope separation and interleaved minimal-carrier checks."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from random import Random
from minimal_carriers import MOVES, FACE, EDGES, CHI, W
from joint_crossover_check import add,sub,mul,assemble,tensor,eliminate_series

if not __debug__: raise SystemExit("Use assertions.")
X=(1,-1,0); Y=(-1,-1,0); Z=(-1,0,-1); U=(1,1,0)
V=(0,1,1); R=(1,0,-1); J=(0,-1,1); K=(0,-1,-1)
DIR=((X,),(Y,Z),(U,V),(R,),(J,),(Z,K))
P=((0,0,0),(1,-1,0),(-2,-1,-1),(1,2,1))
HALF=[d for d in MOVES if next(s for s in d if s)>0]

def unique(A,y,n):
    r=0
    A=[[F(x) for x in a]+[F(b)] for a,b in zip(A,y)]
    for i in range(n):
        j=next((j for j in range(r,3) if A[j][i]),None)
        if j is None:return None
        A[r],A[j]=A[j],A[r]
        d=A[r][i]
        A[r]=[a/d for a in A[r]]
        for j in range(3):
            if j==r:continue
            a=A[j][i];A[j]=[x-a*y for x,y in zip(A[j],A[r])]
        r+=1
    if any(A[k][-1] for k in range(r,3)):return None
    return tuple(A[k][-1] for k in range(r))

def verts(A,y):
    n=len(A)
    for k in range(min(n,3)+1):
        for free in combinations(range(n),k):
            fix=tuple(j for j in range(n) if j not in free)
            cols=tuple(zip(*(A[j] for j in free))) if free else ((),(),())
            for b in product((0,1),repeat=len(fix)):
                rhs=tuple(y[d]-sum(v*A[j][d] for j,v in zip(fix,b)) for d in range(3))
                a=unique(cols,rhs,k)
                if a is None or any(v<0 or v>1 for v in a):continue
                x=[0]*n
                for j,v in zip(free,a):x[j]=v
                for j,v in zip(fix,b):x[j]=v
                yield tuple(x)

def envelope():
    checks=nonempty=0
    for a,b in combinations(range(6),2):
        aa=P[EDGES[a][0]];bb=P[EDGES[b][0]]
        cols=DIR[a]+tuple(mul(x,-1) for x in DIR[b])
        allowed={tuple(x%4 for x in P[j]) for j in set(EDGES[a])&set(EDGES[b])}
        for shift in product((-1,0,1),repeat=3):
            rhs=add(sub(bb,aa),mul(shift,4))
            V=set(verts(cols,rhs))
            for q in V:
                x=tuple(aa[i]+sum(v*d[i] for v,d in zip(q,DIR[a])) for i in range(3))
                assert tuple(y%4 for y in x) in allowed,(a,b,q,shift,x)
            checks+=1
            nonempty+=bool(V)
    assert checks==405 and nonempty==12
    print("rational support envelope systems",checks,"nonempty",nonempty,"all prescribed junctions")

def words(m):
    for I in combinations(range(2*m),m):
        Q=set(I);yield [int(j in Q) for j in range(2*m)]

def mask(m,select):
    L=4*m
    Pm=[mul(q,m) for q in P]
    steps=[];S=set()
    slot=iter(select)
    for i,(a,b) in enumerate(EDGES):
        d=DIR[i]
        route=[d[0]]*m if len(d)==1 else [d[j] for j in next(slot)]
        q=Pm[a];S.add(tuple(t%L for t in q))
        for v in route:
            q=add(q,v);S.add(tuple(t%L for t in q))
        w=W[CHI.index(i)] if i in CHI else (0,0,0)
        assert q==add(Pm[b],mul(w,L))
    assert len(S)==9*m-2
    return S

def count(S,L):
    return sum(tuple((x+y)%L for x,y in zip(p,d)) in S for p in S for d in HALF)

def main():
    envelope()
    for a in range(4):
        incident=[]
        for j,(b,c) in enumerate(EDGES):
            if a==b:incident.append(DIR[j])
            elif a==c:incident.append(tuple(mul(x,-1) for x in DIR[j]))
        assert len(incident)==3
        for U,V in combinations(incident,2):
            assert all(max(map(abs,sub(x,y)))==2 for x,y in product(U,V))
    assert comb(512,256)**3>2**1521
    for m in (1,2,3):
        seen=set()
        for q in product(words(m),repeat=3):
            S=mask(m,q)
            assert count(S,4*m)==9*m
            seen.add(tuple(sorted(S)))
        assert len(seen)==comb(2*m,m)**3
        print("all anchored interleavings m",m,"distinct",len(seen),"no added links")
    rng=Random(71218)
    for m in (4,5,8,16,32,64,128,256):
        for k in range(8):
            qs=[]
            for _ in range(3):
                w=[0]*m+[1]*m;rng.shuffle(w);qs.append(w)
            S=mask(m,qs);L=4*m
            sign=[rng.choice((-1,1)) for _ in range(3)]
            perm=[0,1,2];rng.shuffle(perm)
            shift=[rng.randrange(L) for _ in range(3)]
            S={tuple((a*p[i]+b)%L for i,a,b in zip(perm,sign,shift)) for p in S}
            links,E=assemble(L,S)
            assert len(links)==9*m and not any(d in FACE for p,q,d in links)
            a=tensor(eliminate_series(E),L)
            assert a==tuple(tuple(F(6,5) if i==j else F(2*sign[i]*sign[j],5)
                                  for j in range(3)) for i in range(3))
        print("rotated/interleaved L",L,"8 exact tensors")
    print("anchored masks lower bound at L=1024: binom(512,256)^3 has",
          (comb(512,256)**3).bit_length(),"bits")
    print("PASS: envelope intersections, route families, lifted exact tensors.")
if __name__=="__main__":main()
