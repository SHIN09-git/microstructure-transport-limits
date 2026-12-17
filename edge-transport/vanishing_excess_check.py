#!/usr/bin/env python3
"""Exact plateau control checks for vanishing-excess carriers."""
from collections import defaultdict,deque
from fractions import Fraction as F
from math import isqrt
from rigid_carrier_check import DIR,P,EDGES,W,CHI
from minimal_carriers import FACE
from joint_crossover_check import add,sub,mul,dot,assemble,tensor,eliminate_series,basis,STANDARD

if not __debug__:raise SystemExit("Use assertions.")

def paths(m):
    out=[]
    for (a,b),D in zip(EDGES,DIR):
        q=mul(P[a],m);Q=[q]
        for d in D:
            for _ in range(m):
                q=add(q,d);Q.append(q)
        out.append(Q)
    return out

def fixture(m):
    Q=paths(m);L=4*m
    site=lambda p:tuple(x%L for x in p)
    H={site(p) for route in Q for p in route}
    k=max(1,min(m//4,isqrt(L)))
    # One finite face-attached cluster crossing the branch-0
    # junction and one alongside two groups of long-path steps.
    extra={site(add(p,(1,0,0))) for p in Q[0][:k]}
    extra|={site(add(p,(0,1,0))) for p in Q[1][m-k:m+k]}
    # A distant contiguous high cluster with no carrier attachments.
    extra|={(m+j,m,3*m) for j in range(k)}
    return L,Q,H,extra-H

def geometry(L,Q,H,O,links):
    site=lambda p:tuple(x%L for x in p)
    role=defaultdict(list)
    for i,line in enumerate(Q):
        for j,p in enumerate(line):role[site(p)].append((i,j))
    adj=defaultdict(list)
    for p,q,d in sorted(links):
        t=sub(d,sub(q,p))
        adj[p].append((q,t));adj[q].append((p,mul(t,-1)))
    groups=[];seen=set()
    for p in sorted(O):
        if p in seen:continue
        offset={p:(0,0,0)};seen.add(p);queue=deque([p]);hits=[]
        while queue:
            a=queue.popleft()
            for b,t in adj[a]:
                u=sub(offset[a],t)
                if b in H:
                    hits.append((a,b,t,tuple(role[b])))
                elif b in offset:
                    assert offset[b]==u
                else:
                    assert b not in seen
                    seen.add(b);offset[b]=u;queue.append(b)
        groups.append((p,offset,hits))
    blocks=[set() for _ in Q]
    for root,offset,hits in groups:
        if not hits:continue
        at=defaultdict(list)
        for a,b,t,R in hits:
            for j,i in R: at[j].append(i)
        if len(at)==1:
            (j,V),=at.items()
            blocks[j].update(range(min(V),max(V)))
        else:
            ends=set.intersection(*(set(EDGES[j]) for j in at))
            assert len(ends)==1
            v=next(iter(ends))
            for j,V in at.items():
                if v==EDGES[j][0]:blocks[j].update(range(max(V)))
                else:blocks[j].update(range(min(V),len(Q[j])-1))
    return groups,blocks

def price(L,Q,H,O,links,groups,blocks,e):
    x,y,z=e
    U=(F(0), F(x-y,5),F(-3*x-y-z,5),F(x+3*y+z,5))
    site=lambda p:tuple(x%L for x in p)
    v={}
    def setv(p,u):
        if p in v: assert v[p]==u
        else:v[p]=u
    for i,((a,b),route) in enumerate(zip(EDGES,Q)):
        t=len(route)-1;free=t-len(blocks[i]);assert free>0
        w=W[CHI.index(i)] if i in CHI else (0,0,0)
        jump=L*(U[b]-U[a]+dot(e,w))
        k=0
        for j,p in enumerate(route):
            if j>0:k+=int(j-1 not in blocks[i])
            r=site(p)
            setv(r,L*U[a]+jump*k/free-dot(e,sub(p,r)))
        assert k==free
    assert set(v)==H
    for root,offset,hits in groups:
        if hits:
            a,b,t,R=hits[0]
            c=v[b]+dot(e,sub(t,offset[a]))
        else:c=dot(e,root)
        for a,t in offset.items():setv(a,c+dot(e,t))
        for a,b,t,R in hits:assert v[b]-v[a]+dot(t,e)==0
    assert set(v)==H|O
    cost=0
    for a,b,d in links:
        w=v[b]-v[a]+dot(e,sub(d,sub(b,a)))
        if d in FACE:assert not w
        else:cost+=w*w
    return F(cost,L)

def main():
    print("L excess clusters blocked_progress max_exact_graph_error_times_L_over_excess")
    for m in (16,24,32,48,64,96,128,192,256):
        L,Q,H,O=fixture(m)
        links,cts=assemble(L,H|O)
        groups,blocks=geometry(L,Q,H,O,links)
        G=tensor(eliminate_series(cts),L)
        errs=max(abs(G[i][j]-STANDARD[i][j]) for i in range(3) for j in range(3))
        for e in [basis(i) for i in range(3)]+[add(basis(i),mul(basis(j),s))
                  for i,j in ((0,1),(0,2),(1,2)) for s in (-1,1)]:
            E=sum(G[i][j]*e[i]*e[j] for i in range(3) for j in range(3))
            U=price(L,Q,H,O,links,groups,blocks,e)
            assert U>=E
            if any(e):
                B=sum(STANDARD[i][j]*e[i]*e[j] for i in range(3) for j in range(3))
                assert U-B<=F(32*(len(O)+1),L)*dot(e,e)
        print(L,len(O),len(groups),sum(map(len,blocks)),format(float(errs*L/(len(O)+1)),'.6f'))
    # An O(L) surplus can add a complete face-winding line.
    L=64;S={tuple(x%L for x in p) for route in paths(L//4) for p in route}
    line={(x,3*L//4,L//3) for x in range(L)}
    assert not S&line
    print("linear surplus control",len(line),"sites on a full x-face line")
    print("PASS: constructed voltages exact on all high faces; graph minima independently checked.")
if __name__=="__main__":main()
