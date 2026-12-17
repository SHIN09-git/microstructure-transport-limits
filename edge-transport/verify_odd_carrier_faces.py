#!/usr/bin/env python3
"""Exact symbolic face adjacency check for the two odd-period families.

A lifted segment is P(m)+i*v, 0 <= i <= N(m), m >= 1 integer.  Every
coordinate of P, and N, is affine rational in m.  Segment endpoints
may have duplicate representations; adjacency is checked modulo L.
"""
from fractions import Fraction as F
from itertools import product
from math import ceil, floor, lcm
from minimal_carriers import data, witness, cyclevectors, FACE

if not __debug__: raise SystemExit("Run with assertions.")
ZERO=(0,0); ONE=(0,1)
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def neg(a): return (-a[0],-a[1])
def sub(a,b): return add(a,neg(b))
def mul(a,c): return (a[0]*c,a[1]*c)
def div(a,c): return (F(a[0],c), F(a[1],c))
def at(a,m): return a[0]*m+a[1]
def translated(P,v,i): return tuple(add(x,mul(i,s)) for x,s in zip(P,v))

def blocks(r):
    X=(1,-1,0); Y=(-1,-1,0); Z=(-1,0,-1)
    U=(1,1,0); V=(0,1,1); W=(1,0,-1)
    J=(0,-1,1); K=(0,-1,-1); A=(1,0,0)
    B=(0,1,0); C=(0,0,1)
    m=(1,0); mp=(1,1)
    if r==1:
        return (((m,X),),((m,Y),(m,Z)),((m,U),(m,V),(ONE,B)),
                ((m,W),(ONE,A)),((m,J),),((mp,Z),(m,K)))
    assert r==3
    return (((mp,X),),((ONE,tuple(-x for x in A)),(m,Y),(m,Z),(ONE,K)),
            ((mp,U),(m,V),(ONE,B)),((mp,W),),((m,J),),
            ((mp,Z),(m,K),(ONE,tuple(-x for x in C))))

def segments(r):
    pts1,edges=data(4+r);pts2,_=data(8+r)
    PP=[tuple((q-p,2*p-q) for p,q in zip(a,b)) for a,b in zip(pts1,pts2)]
    out=[];known=[]
    for (a,b,w),Q in zip(edges,blocks(r)):
        P=PP[a]
        for n,v in Q:
            assert n[0]>=0 and at(n,1)>=1
            end=translated(P,v,n)
            out.append((P,v,n))
            if sum(map(abs,v))==1:
                assert n==ONE
                known.append((P,v) if max(v)==1 else (end,tuple(-z for z in v)))
            P=end
        assert P==tuple(add(p,(4*z,r*z)) for p,z in zip(PP[b],w))
    if r==1: known.append((((2,0),(-1,0),(-1,-1)),(0,0,1)))
    assert len(known)==3
    # Pairwise differences between any segment endpoints are < 2L-1.
    ends=[P for P,v,n in out]+[translated(P,v,n) for P,v,n in out]
    for a,b in product(ends,repeat=2):
        for x,y in zip(a,b):
            q=sub((8,2*r-2),sub(x,y))
            assert q[0]>=0 and at(q,1)>=0
    return out,known

def interval(ge,eq=()):
    lo=F(1);hi=None
    for a,b in eq:
        if a:
            m=-F(b,a)
            lo=max(lo,m);hi=m if hi is None else min(hi,m)
        elif b:
            return None
    for a,b in ge:
        if a>0: lo=max(lo,-F(b,a))
        elif a<0:
            m=-F(b,a)
            hi=m if hi is None else min(hi,m)
        elif b<0: return None
    if hi is not None and ceil(lo)>floor(hi): return None
    return lo,hi

def check_line(r,P,v,i,j,ge,eq,face,known):
    I=interval(ge,eq)
    if I is None: return 0
    lo,hi=I
    d=lcm(*(F(t).denominator for a in (i,j) for t in a))
    q=translated(P,v,i)
    targets=[t for t,b in known if b==face]
    if hi is None:
        base=ceil(lo)
        can=[m for m in range(base,base+d) if at(i,m)%1==0 and at(j,m)%1==0]
        if not can: return 0
        def identically_mod(P,U):
            for a,b in zip(P,U):
                s,t=sub(a,b)
                z=F(s,4)
                if z%1 or t!=r*z: return False
            return True
        assert any(identically_mod(q,t) for t in targets),(r,i,j,ge,eq,q,targets)
        return 1
    n=0
    for m in range(ceil(lo),floor(hi)+1):
        if at(i,m)%1 or at(j,m)%1: continue
        L=4*m+r
        assert any(all((at(a,m)-at(b,m))%L==0 for a,b in zip(q,t)) for t in targets),(r,m,q,targets)
        n+=1
    return n

def check_pair(r,S,T,z,face,known):
    P,v,N=S; Q,w,M=T
    # j*w - i*v = face + L*z - (Q-P)
    b=[add((4*k,r*k+y),sub(p,q)) for p,q,k,y in zip(P,Q,z,face)]
    for u,k in ((0,1),(0,2),(1,2)):
        det=w[u]*v[k]-v[u]*w[k]
        if not det: continue
        i=div(sub(mul(b[u],w[k]),mul(b[k],w[u])),det)
        j=div(sub(mul(b[u],v[k]),mul(b[k],v[u])),det)
        return check_line(r,P,v,i,j,(i,j,sub(N,i),sub(M,j)),
                          [sub(sub(mul(j,y),mul(i,x)),c)
                           for x,y,c in zip(v,w,b)],face,known)
    h=next(k for k,y in enumerate(w) if y)
    a=v[h]*w[h]
    assert a in (-1,1) and all(x==a*y for x,y in zip(v,w))
    B=mul(b[h],w[h]); eq=[sub(mul(B,y),c) for y,c in zip(w,b)]
    lo=[ZERO,neg(B) if a==1 else sub(B,M)]
    hi=[N,sub(M,B) if a==1 else B]
    count=0
    for lower,upper in product(lo,hi):
        ge=[sub(lower,x) for x in lo]+[sub(x,upper) for x in hi]+[sub(upper,lower)]
        I=interval(ge,eq)
        if I is None: continue
        lm,hm=I
        if hm is None:
            # Otherwise infinitely many periods would have more than one
            # point on this pair of parallel segments.
            assert lower==upper,(r,S,T,z,face,lower,upper,I)
            count+=check_line(r,P,v,lower,add(mul(lower,a),B),ge,eq,face,known)
        else:
            targets=[t for t,d in known if d==face]
            for m in range(ceil(lm),floor(hm)+1):
                L=4*m+r
                for i in range(ceil(at(lower,m)),floor(at(upper,m))+1):
                    p=translated(P,v,(0,i))
                    assert any(all((at(s,m)-at(t,m))%L==0 for s,t in zip(p,U)) for U in targets),(r,m,i,S,T,z,face)
                    count+=1
    return count

def main():
    axes=[(1,0,0),(0,1,0),(0,0,1)]
    for r in (1,3):
        S,known=segments(r)
        checks=0;matches=0
        for s,t,face,z in product(S,S,axes,product((-1,0,1),repeat=3)):
            matches+=check_pair(r,s,t,z,face,known)
            checks+=1
        print("L mod 4",r,"segments",len(S),"systems",checks,"matches",matches,
              "face links at most",len(known))
    S,_=witness(3)
    assert cyclevectors(S,3,FACE)==(set(),3)
    print("PASS: no face winding for every odd period, including L=3.")

if __name__=="__main__":
    main()
