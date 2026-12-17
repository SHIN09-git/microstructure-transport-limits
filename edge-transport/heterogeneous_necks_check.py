#!/usr/bin/env python3
"""Exact heterogeneous series graph and rare-contact limit controls."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations,product
from random import Random
import sympy as s
from vanishing_excess_check import paths
from joint_crossover_check import assemble,sub,neg,eliminate_series,tensor,energy,EDGES,CHI,W

if not __debug__:raise SystemExit("Use assertions.")
ELL=(1,2,2,1,1,2)

def full_and_series(m,rng):
    L=4*m;P=paths(m);f=lambda x:tuple(a%L for a in x)
    H={f(q) for route in P for q in route}
    A,_=assemble(L,H)
    weights={};lengths=[]
    for Q in P:
        R=F(0)
        for x,y in zip(Q,Q[1:]):
            d=sub(y,x)
            z=(f(x),f(y),d) if next(t for t in d if t)>0 else (f(y),f(x),neg(d))
            assert z not in weights
            u=F(rng.randrange(1,8),rng.choice([1,3,15,1031,10241]))
            weights[z]=u;R+=1/u
        lengths.append(R)
    assert set(weights)==A
    full=[]
    for (a,b,d),w in sorted(weights.items()):
        t=sub(d,sub(b,a))
        assert all(x%L==0 for x in t)
        full.append((a,b,tuple(x//L for x in t),w))
    reduced=eliminate_series(full)
    arms=[(a,b,W[CHI.index(i)] if i in CHI else (0,0,0),1/lengths[i])
          for i,(a,b) in enumerate(EDGES)]
    A=tensor(reduced,L);B=tensor(arms,L)
    assert A==B and len(reduced)==6
    return len(H),len(full),len(reduced)

def rank_mask(flags):
    groups=[{i} for i in range(4)]
    for u,(a,b) in zip(flags,EDGES):
        if not u:continue
        i=next(i for i,g in enumerate(groups) if a in g)
        j=next(j for j,g in enumerate(groups) if b in g)
        if i==j:continue
        groups[i]|=groups[j];groups.pop(j)
    return sum(flags)-4+len(groups)

def rare():
    p=s.symbols('p')
    bins=defaultdict(lambda:s.S(0))
    table=[0]*4
    for keep in product((0,1),repeat=6):
        R=rank_mask(keep)
        table[R]+=1
        wt=s.prod(p**w if i else 1-p**w for i,w in zip(keep,ELL))
        bins[R]+=wt
    assert s.simplify(sum(bins.values()))==1
    assert s.factor(bins[3])==p**9
    print("surviving edge subsets by rank:",table,"; probability rank3",p**9)
    print("rank3 at p=exp(-c/4): exp(-9*c/4)")
    for r in range(4):
        print("rank",r,"probability polynomial",s.factor(bins[r]))

def one():
    print("single-defect exact normalized weak energy limit with symmetric unit widths")
    e=(1,0,-1) # length squared 2; unit e is e/sqrt(2)
    for L in (16,64,256,1024):
        T0=1;T1=L*L
        R=[F(L*l,4)*T0 for l in ELL];R[3]+=T1-T0
        E=[(a,b,W[CHI.index(q)] if q in CHI else (0,0,0),1/R[q])
           for q,(a,b) in enumerate(EDGES)]
        weak=energy(E,e)*T1/2
        assert weak>0 and weak<F(1,2)
        print("L",L,"T1*normalized_unit_direction_energy",weak)

def main():
    rng=Random(17123)
    for m in (2,3,4,9,17,64):
        print("L",4*m,"occupied/full/reduced",full_and_series(m,rng))
    rare();one()
    print("PASS: exact heterogeneous full/series equivalence and 64 rank events.")
if __name__=="__main__":
    main()
