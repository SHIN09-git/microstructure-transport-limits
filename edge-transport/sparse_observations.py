#!/usr/bin/env python3
"""Exact signed-contact, folded-data and probe controls."""
from collections import Counter,deque
from fractions import Fraction as F
from itertools import combinations,product
from random import Random
import sympy as S
from minimal_carriers import MOVES
from rigid_carrier_check import mask
from vanishing_excess_check import fixture
from joint_crossover_check import basis,add,mul,sub

if not __debug__:raise SystemExit("Use assertions.")
PAIRS=((0,1),(0,2),(1,2))
def minus(a):return tuple(-x for x in a)
def site(p,L):return tuple(x%L for x in p)
def transform(H,L,sign,shift):
    return {site(tuple(a*x+b for a,x,b in zip(sign,p,shift)),L) for p in H}
def counts(H,L):
    return tuple(tuple(sum(site(add(p,add(basis(i),mul(basis(j),s))),L)
                          in H for p in H) for s in (1,-1)) for i,j in PAIRS)
def folds(H,L):
    # The complete folded oriented pair histogram, not sampled offsets.
    return Counter(tuple(sorted(min(x,L-x) for x in site(sub(p,q),L)))
                   for p in H for q in H)
def probe(H,L):
    memo={}
    def query(p):
        if p not in memo:memo[p]=p in H
        return memo[p]
    reached={(0,y,z) for y in range(L) for z in range(L) if query((0,y,z))}
    Q=deque(sorted(reached))
    while Q:
        p=Q.popleft()
        for v in MOVES:
            q=site(add(p,v),L)
            if q not in reached and query(q):
                reached.add(q);Q.append(q)
    assert len(memo)<=L*L+18*len(H)
    return reached,len(memo)

def relative_symbols():
    a,b,l=S.symbols('a b l',positive=True)
    u=S.Matrix([1,1,1]);v=S.Matrix([1,1,-1])
    X=a*S.eye(3)+b*u*u.T/3;Y=a*S.eye(3)+b*v*v.T/3
    t=F(4,9)*b*b/(a*(a+b))
    assert S.factor((X-l*Y).det()-(1-l)*a*a*(a+b)*(l*l-2*(1+t)*l+1))==0
    H=S.factor((X-l*Y).det().subs({a:F(4,5),b:F(6,5)}))
    r=(7+2*S.sqrt(6))/5
    assert S.simplify(H.subs(l,r))==0
    f=(S.sqrt(6)+1)/S.sqrt(5)
    assert S.simplify(f*f-r)==0
    print("strong contact limit worst directional ratio",r,"minimax",f,
          "Loewner tensor minimax",S.sqrt(F(5,2)))

def main():
    rng=Random(613)
    for m in (4,8,16,32):
        L=4*m
        w=[]
        for _ in range(3):
            q=[0]*m+[1]*m;rng.shuffle(q);w.append(q)
        H=mask(m,w);fold=folds(H,L)
        for signs in product((-1,1),repeat=3):
            A=transform(H,L,signs,tuple(rng.randrange(L) for _ in range(3)))
            assert folds(A,L)==fold
            for (i,j),(p,q) in zip(PAIRS,counts(A,L)):
                assert (p,q)==((2*m,m) if signs[i]*signs[j]==1 else (m,2*m))
        print("L",L,"8 reflections: same full folded pairs; exact signed margins",m)
    for m in (16,32,64,128,256):
        L,Q,H,O=fixture(m)
        signs=tuple(rng.choice((-1,1)) for _ in range(3))
        shift=tuple(rng.randrange(L) for _ in range(3))
        HV=transform(H,L,signs,shift)
        A=HV|transform(O,L,signs,shift)
        Z,b=probe(A,L)
        assert HV<=Z
        assert all((p-q)*signs[i]*signs[j]>0
                   for (i,j),(p,q) in zip(PAIRS,counts(Z,L)))
        print("slice","L",L,"occupied",len(A),"seen high",len(Z),"label reads",b)
    L=16;H=mask(4,[[0]*4+[1]*4]*3);q=L**3//(4*len(H))
    probes=list(product(range(L),repeat=3));rng.shuffle(probes);probes=probes[:q]
    for sign in ((1,1,1),(-1,1,1)):
        A=transform(H,L,sign,(0,0,0))
        hit={site(sub(p,h),L) for p in probes for h in A}
        assert len(hit)<=q*len(H)
    print("translation control:",q,"fixed all-zero-route probes, union bound",F(q*len(H),L**3))
    relative_symbols()
    print("PASS: exact pair counts, folded invariance, plane-plus-graph probes, minimax algebra.")
if __name__=="__main__":
    main()
