#!/usr/bin/env python3
"""Exact partial-bridge local matrices and 3D prism graph."""
import sympy as s
from collections import defaultdict,deque
from itertools import product
from multiterminal import (network,graph_minimum,circ_order,
    triangles_incident,tri_high,reduce_vertex,RT,AXES,L,F,dot)
if not __debug__: raise SystemExit("Use assertions.")

def local():
    T,eta,h=s.symbols('T eta h',positive=True)
    C=s.Matrix(4,4,lambda i,j:2 if i==j else -1 if (i-j)%2 else 0)
    v=s.Matrix([1,0,-1,0]);B=h*v*v.T/2
    D=B/T+eta*T*C/h
    V=s.Matrix([[1,1,1,0],[1,-1,0,1],[1,1,-1,0],[1,-1,0,-1]])
    gs=(0,4*eta*T/h,h/T+2*eta*T/h,2*eta*T/h)
    assert (D*V-V*s.diag(*gs)).applyfunc(s.simplify)==s.zeros(4)
    q=s.Matrix([1,-1,0,0]);B1=h*q*q.T/2
    assert B*C==C*B and B1*C!=C*B1
    print("one opposite plug: exact four-mode matrix",gs)
    print("adjacent plug: partition and angular matrices need not commute")

def fixture():
    N,E,_=network()
    ids={p:i for i,p in enumerate(N)}
    strong=[]
    for i,j,k in product(range(L),repeat=3):
        if (i+j)%2: continue
        H=[(*t,k) for t in circ_order(triangles_incident([(i,j)]),(i,j))
           if tri_high(*t,k)]
        a,b=H[0],H[2]
        A,B=reduce_vertex(*a),reduce_vertex(*b)
        d=tuple((b[t]-B[t])-(a[t]-A[t]) for t in (0,1,3))
        strong.append((ids[A],ids[B],d))
    assert len(strong)==4
    groups=defaultdict(list)
    for i,j,d in strong:
        if i>j:i,j,d=j,i,tuple(-x for x in d)
        groups[i,j].append(d)
    assert len(groups)==2 and all(len(g)==2 for g in groups.values())
    shifts=[tuple(y-x for x,y in zip(a,b)) for a,b in groups.values()]
    assert all(v in ((2,2,0),(-2,-2,0)) for v in shifts)
    x,y,z=s.symbols('x y z',real=True)
    G=sum(dot(v,(x,y,z))**2/2 for v in shifts)/L**3
    assert s.expand(G-(x+y)**2/2)==0
    print("unit strong link graph",s.factor(G))
    weak=[(i,j,t,1 if w==F(1,2) else w) for i,j,t,w in E if w!=(RT-1)/2]
    return N,strong,weak

def restricted(N,strong,weak,e):
    adj=defaultdict(list)
    for i,j,d in strong:
        adj[i].append((j,d));adj[j].append((i,tuple(-x for x in d)))
    root={};offset={}
    for i in range(len(N)):
        if i in root: continue
        root[i]=i;offset[i]=(0,0,0);Q=deque([i])
        while Q:
            u=Q.popleft()
            for v,d in adj[u]:
                w=tuple(x-y for x,y in zip(offset[u],d))
                if v in root:
                    assert root[v]==i and dot(e,tuple(x-y for x,y in zip(w,offset[v])))==0
                else:
                    root[v]=i;offset[v]=w;Q.append(v)
    R=sorted(set(root.values()))
    rr={u:i for i,u in enumerate(R)}
    E=[(rr[root[i]],rr[root[j]],tuple(x+y-z for x,y,z in zip(d,offset[j],offset[i])),w)
       for i,j,d,w in weak]
    return graph_minimum(R,E,e)

def main():
    local()
    N,W,E=fixture()
    a,b,c=[restricted(N,W,E,e) for e in ((1,-1,0),(0,0,1),(1,-1,1))]
    assert (a,b,c)==(5,2+RT,7+RT) and s.simplify(c-a-b)==0
    print("strong-nullspace weak graph on (1,-1,0),(0,0,1):",
          a,b,"; mixed entry",s.simplify((c-a-b)/2))
    print("physical directional prefactors: diagonal",s.pi/8,
          "; antidiagonal",10/s.pi,"; vertical",4*(2+RT)/s.pi)
    print("PASS: local symbolic identities, lifted winding, exact weak graph.")

if __name__=="__main__":
    main()
