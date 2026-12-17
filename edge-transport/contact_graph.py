#!/usr/bin/env python3
"""Finite voxel contact graphs and exact directional coefficients.

Cube i occupies i+[0,1]^3. Enumerate physical contacts in the lift before
reducing modulo L. This does not solve the continuum cell problem.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, product
import json

if not __debug__:
    raise SystemExit("Keep assertions enabled (no python -O).")
AXES = tuple(tuple(int(i == j) for i in range(3)) for j in range(3))
ZERO = (0, 0, 0)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def neg(a): return tuple(-x for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))

def rank(vs):
    basis = {}
    for v in vs:
        v = list(map(F,v))
        for i in range(len(v)):
            a = v[i]
            if a:
                if i in basis: v = [x-a*y for x,y in zip(v,basis[i])]
                else:
                    basis[i] = [x/a for x in v]
                    break
    return len(basis)

class Grid:
    def __init__(self,L,H):
        self.L = int(L)
        assert self.L > 0 and self.L == L
        self.high = frozenset(tuple(i) for i in H)
        assert all(len(i)==3 and all(isinstance(a,int) and 0<=a<self.L for a in i)
                   for i in self.high)
        self.nodes = tuple(product(range(L),repeat=3))
        self.idx = {i:m for m,i in enumerate(sorted(self.high))}
        self.h = len(self.high)

    def red(self,i):
        return tuple(j % self.L for j in i)

    def ishigh(self,i):
        return self.red(i) in self.high

    def edge(self,u,v):
        """Reduced u,v and actual affine displacement of their lattice wraps."""
        x,y = self.red(u),self.red(v)
        return (self.idx[x],self.idx[y],sub(sub(v,y),sub(u,x)))

    def faces(self):
        return [self.edge(u,add(u,z)) for u in sorted(self.high)
                for z in AXES if self.ishigh(add(u,z))]

    def contacts(self):
        result = []
        for v in self.nodes:
            for j,k in combinations(range(3),2):
                u=tuple(sub(v,z) for z in (ZERO,AXES[j],AXES[k],add(AXES[j],AXES[k])))
                state=tuple(self.ishigh(x) for x in u)
                if state==(True,False,False,True):
                    result.append(self.edge(u[0],u[3]))
                elif state==(False,True,True,False):
                    result.append(self.edge(u[1],u[2]))
        return result

    def complete(self,connectivity=3):
        """Reference cube-adjacency graph: 1 faces, 2 edges, 3 vertices."""
        dirs = [z for z in product((-1,0,1),repeat=3)
                if 1<=sum(map(abs,z))<=connectivity and next(a for a in z if a)>0]
        return [self.edge(u,add(u,z)) for u in sorted(self.high) for z in dirs
                if self.ishigh(add(u,z))]

def lift(n,edges):
    """A forest and the remaining signed affine displacements."""
    adj=defaultdict(list)
    for u,v,d in edges:
        adj[u].append((v,d))
        adj[v].append((u,neg(d)))
    group=[None]*n
    offset=[None]*n
    roots=[]
    for s in range(n):
        if group[s] is not None:
            continue
        group[s]=len(roots)
        roots.append(s)
        offset[s]=ZERO
        pending=deque([s])
        while pending:
            u=pending.popleft()
            for v,d in adj[u]:
                if group[v] is None:
                    group[v]=group[u]
                    offset[v]=sub(offset[u],d)
                    pending.append(v)
    residues=[add(sub(offset[v],offset[u]),d) for u,v,d in edges]
    return roots,group,offset,residues

def solve(A,b):
    """Exact elimination of a graph Laplacian after pinning its kernels."""
    if not A: return []
    n=len(A)
    R=[list(map(F,row))+[F(i)] for row,i in zip(A,b)]
    for j in range(n):
        assert R[j][j]>0, (j,R[j][j])
        for i in range(j+1,n):
            if not R[i][j]: continue
            t=R[i][j]/R[j][j]
            for k in range(j,n+1):
                R[i][k]-=t*R[j][k]
    x=[F(0)]*n
    for j in reversed(range(n)):
        x[j]=(R[j][-1]-sum(a*y for a,y in zip(R[j][j+1:n],x[j+1:n])))/R[j][j]
    assert all(dot(row,x)==bp for row,bp in zip(A,b))
    return x

def coefficient(G,e):
    """Exact edge-network coefficient; None means a face-winding direction."""
    Fedges,Eedges=G.faces(),G.contacts()
    roots,c,p,r=lift(G.h,Fedges)
    if any(dot(e,z) for z in r):
        return None
    data=[(c[u],c[v],add(sub(p[v],p[u]),d)) for u,v,d in Eedges]
    free_roots,_,_,edge_residues=lift(len(roots),data)
    free=sorted(set(range(len(roots)))-set(free_roots))
    index={a:i for i,a in enumerate(free)}
    n=len(free)
    A=[[0]*n for _ in range(n)]
    b=[F(0)]*n
    for u,v,d in data:
        if u==v: continue
        k,j = index.get(u),index.get(v)
        s=dot(e,d)
        if k is not None: A[k][k]+=1;b[k]+=s
        if j is not None: A[j][j]+=1;b[j]-=s
        if k is not None and j is not None: A[k][j]-=1;A[j][k]-=1
    solution=solve(A,b)
    z={a:solution[i] for a,i in index.items()}
    net=[F(0)]*len(roots)
    energy=F(0)
    for u,v,d in data:
        R=z.get(v,0)-z.get(u,0)+dot(e,d)
        energy+=R**2
        net[u]-=R
        net[v]+=R
    assert not any(net)
    assert bool(energy)==any(dot(e,r) for r in edge_residues)
    return energy/G.L**3

def project_rank(n,edges):
    """Independent winding rank from matrix [incidence | affine shifts]."""
    R=[]
    for u,v,d in edges:
        row=[0]*n
        row[u]-=1
        row[v]+=1
        R.append(row+list(d))
    return rank(R)-rank(row[:-3] for row in R)

def same_span(r,s):
    return rank(r)==rank(s)==rank(r+s)

def model_examples():
    L=2
    vox=list(product(range(L),repeat=3))
    cb=Grid(L,(x for x in vox if sum(x)%2==0))
    assert [coefficient(cb,ex) for ex in AXES]==[2,2,2]
    for ex,ey in combinations(AXES,2):
        assert coefficient(cb,add(ex,ey))==4
    dc=Grid(L,[(0,0,0),(1,1,1)])
    assert [coefficient(dc,ex) for ex in AXES]==[0,0,0]
    assert rank(lift(dc.h,dc.complete())[3])==3
    extruded=Grid(L,(x for x in vox if (x[0]+x[1])%2==0))
    assert [coefficient(extruded,ex) for ex in AXES]==[1,1,None]
    planes=Grid(L,(x for x in vox if (x[0]+x[1])%2==0 and x[2]==0))
    assert [coefficient(planes,ex) for ex in AXES]==[F(1,2),F(1,2),0]
    high=Grid(1,[ZERO]); low=Grid(1,[])
    assert [coefficient(high,e) for e in AXES]==[None]*3
    assert [coefficient(low,e) for e in AXES]==[0]*3
    return cb,dc,extruded,planes

def exhaustive():
    vox=list(product((0,1),repeat=3))
    counts=Counter()
    for mask in range(256):
        G=Grid(2,[x for j,x in enumerate(vox) if mask>>j&1])
        f=G.faces(); t=f+G.contacts(); w=G.complete()
        rf,rt,rw=[lift(G.h,x)[3] for x in (f,t,w)]
        assert same_span(rt,lift(G.h,G.complete(2))[3])
        assert rank(rf)==project_rank(G.h,f)
        assert rank(rt)==project_rank(G.h,t)
        assert rank(rw)==project_rank(G.h,w)
        for e in AXES+((1,-1,2),(2,3,-1),(1,1,1)):
            q=coefficient(G,e)
            if q is None:
                assert any(dot(e,z) for z in rf)
            else:
                assert (q>0)==any(dot(e,z) for z in rt)
        counts[rank(rf),rank(rt),rank(rw)]+=1
    assert sum(counts.values())==256
    return counts

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--self-test",action="store_true",help="also enumerate all 2x2x2 masks")
    p.add_argument("--mask",help='JSON: {"L":2,"high":[[0,0,0],...]}')
    p.add_argument("--axis",nargs=3,default=None,help="integer or rational direction")
    a=p.parse_args()
    if a.mask:
        with open(a.mask) as f: s=json.load(f)
        G=Grid(s["L"],s["high"])
        e=tuple(map(F,a.axis)) if a.axis else AXES[0]
        Fd=G.faces(); Ed=G.contacts(); E=lift(G.h,Fd+Ed)[3]
        print("high voxels",G.h,"high faces",len(Fd),"alternating edges",len(Ed))
        print("face and edge winding ranks",rank(lift(G.h,Fd)[3]),rank(E))
        print("directional coefficient (None=face winding):",coefficient(G,e))
    else:
        names=("checkerboard","only-point","columnar","single-checkered-sheet")
        for name,G in zip(names,model_examples()):
            print(name, [str(coefficient(G,e)) for e in AXES])
        if a.self_test:
            counts=exhaustive()
            print("all 256 binary 2x2x2 cells; face, edge and vertex-inclusive winding ranks")
            for (r,s,t),f in sorted(counts.items()): print(r,s,t,f)
        print("PASS: exact contact graph checks (analytic proof separate)")

if __name__=="__main__": main()
