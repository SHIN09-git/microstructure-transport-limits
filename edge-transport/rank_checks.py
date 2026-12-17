#!/usr/bin/env python3
"""Finite catalogue controls using exact incidence-rank tests."""
from collections import Counter
from itertools import combinations_with_replacement, product
from fractions import Fraction as F
from math import comb
from pathlib import Path
from contact_graph import Grid, rank, project_rank, lift, coefficient, AXES, exhaustive
if not __debug__: raise SystemExit("Use assertions.")

def read(L,fn):
    lines=Path(__file__).with_name(fn).read_text().splitlines()
    n=L**3
    assert lines[0]==f"L {L} lo 0 hi {1<<n}"
    assert lines[-1]==f"total {1<<n}"
    vox=list(product(range(L),repeat=3))
    out={}
    counts=Counter(); weights=Counter()
    for s in lines[2:-1]:
        a,b,c,k,f,w=map(int,s.split())
        assert 0<=a<=b<=c<=3 and f>0 and 0<=w<1<<n and w.bit_count()==k
        key=((a,b,c),k)
        assert key not in out
        out[key]=(f,w)
        counts[(a,b,c)]+=f
        weights[k]+=f
        G=Grid(L,[x for j,x in enumerate(vox) if w>>j&1])
        assert tuple(project_rank(G.h,G.complete(t)) for t in (1,2,3))==(a,b,c)
    assert weights=={k:comb(n,k) for k in range(n+1)}
    return out,counts

def check():
    rows,c2=read(2,"rank-2.txt")
    assert c2==exhaustive()
    r3,c3=read(3,"rank-3-all.txt")
    assert set(c3)==set(combinations_with_replacement(range(4),3))
    for R,k,mq in [((1,2,2),5,(2106,87)),((1,2,3),6,(5184,262834))]:
        assert min(n for rr,n in r3 if rr==R)==k and r3[R,k]==mq
        n,w=mq
        mask=Grid(3,[x for j,x in enumerate(product(range(3),repeat=3)) if w>>j&1])
        q=[coefficient(mask,e) for e in AXES]
        print("rank",*R,"total",c3[R],"min sites",k,"at min",n,
              "least mask",w,"G directions",list(map(str,q)))
        assert q==([0,F(1,3),None] if k==5 else [F(1,6),None,0])
    for L in (3,4,5,8,16):
        G=Grid(L,[(0,0,z) for z in range(L)]+[(0,y,int(y<L-1)) for y in range(1,L)])
        assert G.h==2*L-1
        faces=G.faces();edges=faces+G.contacts()
        assert rank(lift(G.h,faces)[3])==1 and rank(lift(G.h,edges)[3])==2
        assert [coefficient(G,e) for e in AXES]==[0,F(1,L),None]
    print(len(r3),"nonempty 3x3x3 catalogue rows verified via least witnesses and budgets")
    print("PASS: incidence ranks, counts by occupancy, exact axial/edge examples.")

if __name__=="__main__": check()
