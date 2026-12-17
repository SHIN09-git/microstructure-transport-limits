#!/usr/bin/env python3
"""Exact sparse K4 network checks; no continuum PDE is solved."""
from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import combinations
from minimal_carriers import data, EDGES, MOVES, FACE, CHI, W
from verify_odd_carrier_faces import blocks as odd_blocks

if not __debug__: raise SystemExit("Use assertions.")
ZER=(0,0,0)
STANDARD=tuple(tuple(F(6 if i==j else 2,5) for i in range(3)) for j in range(3))

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def sub(a,b):return add(a,neg(b))
def mul(a,m):return tuple(x*m for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def basis(i):return tuple(int(j==i) for j in range(3))

def blocks(r):
    if r%2: return odd_blocks(r)
    X=(1,-1,0);Y=(-1,-1,0);Z=(-1,0,-1)
    U=(1,1,0);V=(0,1,1);W=(1,0,-1)
    J=(0,-1,1);K=(0,-1,-1);D=(1,0,1)
    m=(1,0);plus=(1,1)
    if r==0:return (((m,X),),((m,Y),(m,Z)),((m,U),(m,V)),
                   ((m,W),),((m,J),),((m,Z),(m,K)))
    return (((plus,X),),((plus,Y),(m,Z)),((m,U),(m,V),((0,1),D)),
            ((m,W),),((plus,J),),((m,Z),(plus,K)))

def carrier(L):
    m,r=divmod(L,4)
    P,E=data(L)
    path=blocks(r)
    site=lambda p:tuple(v%L for v in p)
    S={site(q) for q in P}
    edges=set();lengths=[]
    for (a,b,w),T in zip(E,path):
        p=P[a];length=0
        for (k,c),d in T:
            q=k*m+c
            assert q>=0
            for _ in range(q):
                n=add(p,d)
                edge=(site(p),site(n),d) if next(x for x in d if x)>0 else (site(n),site(p),neg(d))
                assert edge not in edges
                edges.add(edge)
                S.add(site(n));p=n;length+=1
        assert p==add(P[b],mul(w,L))
        lengths.append(length)
    assert len(S)==(9*L+3)//4-2+int(r==3)
    return S,edges,lengths

def assemble(L,S):
    vv=[d for d in MOVES if next(x for x in d if x)>0]
    get=lambda p:tuple(x%L for x in p)
    all_links={(p,q,d) for p in S for d in vv if (q:=get(add(p,d))) in S}
    adj=defaultdict(list)
    for p,q,d in all_links:
        if d not in FACE:continue
        t=sub(d,sub(q,p))
        adj[p].append((q,t))
        adj[q].append((p,neg(t)))
    root={};c={}
    for p in sorted(S):
        if p in root:continue
        root[p]=p;c[p]=ZER;Q=deque([p])
        while Q:
            a=Q.popleft()
            for b,t in adj[a]:
                v=sub(c[a],t)
                if b in c: assert v==c[b] and root[b]==p
                else: root[b]=p;c[b]=v;Q.append(b)
    contacts=[]
    for p,q,d in sorted(all_links):
        if d in FACE: continue
        w=add(sub(d,sub(q,p)),sub(c[q],c[p]))
        assert all(x%L==0 for x in w)
        contacts.append((root[p],root[q],tuple(x//L for x in w),F(1)))
    return all_links,contacts

def eliminate_series(edges):
    used={};adj=defaultdict(set);next_id=0;loops=[]
    def add_edge(p,q,w,c):
        nonlocal next_id
        if p==q:
            if any(w):loops.append((p,q,w,c))
            return
        j=next_id
        used[j]=(p,q,w,c);adj[p].add(j);adj[q].add(j)
        next_id+=1
    for edge in edges:add_edge(*edge)
    Q=deque(p for p,A in adj.items() if len(A)==2)
    while Q:
        p=Q.popleft()
        if len(adj[p])!=2:continue
        branch=[]
        for j in sorted(adj[p]):
            a,b,w,c=used.pop(j)
            assert p in (a,b)
            n,t=(b,w) if p==a else (a,neg(w))
            adj[n].remove(j);adj[p].remove(j)
            branch.append((n,t,c))
        (a,s,c),(b,t,d)=branch
        add_edge(a,b,sub(t,s),c*d/(c+d))
        for u in {a,b}:
            if len(adj[u])==2:Q.append(u)
    return list(used.values())+loops

def solve(A,B):
    n=len(B)
    for i in range(n):
        j=next(j for j in range(i,n) if A[j][i])
        A[i],A[j]=A[j],A[i];B[i],B[j]=B[j],B[i]
        s=A[i][i]; A[i]=[x/s for x in A[i]];B[i]/=s
        for j in range(n):
            if j==i:continue
            s=A[j][i]
            A[j]=[x-s*y for x,y in zip(A[j],A[i])];B[j]-=s*B[i]
    return B

def energy(edges,e):
    adj=defaultdict(set)
    for a,b,w,c in edges:
        adj[a].add(b);adj[b].add(a)
    seen=set();free=[]
    for a in sorted(adj):
        if a in seen:continue
        seen.add(a);Q=[a]
        while Q:
            x=Q.pop()
            for y in adj[x]:
                if y in seen:continue
                seen.add(y);Q.append(y);free.append(y)
    ind={u:i for i,u in enumerate(free)}
    n=len(ind);A=[[F(0)]*n for _ in range(n)];B=[F(0)]*n
    for a,b,w,c in edges:
        D=defaultdict(int)
        if a in ind:D[ind[a]]-=1
        if b in ind:D[ind[b]]+=1
        for i,x in D.items():
            B[i]-=c*x*dot(w,e)
            for j,y in D.items():
                A[i][j]+=c*x*y
    s=dict(zip(free,solve(A,B)))
    assert all(sum(c*((1 if b==u else 0)-(1 if a==u else 0))*
                   (s.get(b,0)-s.get(a,0)+dot(w,e)) for a,b,w,c in edges)==0 for u in free)
    return sum(c*(s.get(b,0)-s.get(a,0)+dot(w,e))**2 for a,b,w,c in edges)

def tensor(edges,L=1):
    ee=[L*energy(edges,basis(i)) for i in range(3)]
    q=[[None]*3 for _ in range(3)]
    for i,x in enumerate(ee):q[i][i]=x
    for i,j in combinations(range(3),2):
        q[i][j]=q[j][i]=(L*energy(edges,add(basis(i),basis(j)))-ee[i]-ee[j])/2
    return tuple(map(tuple,q))

def ideal(lengths):
    return [(a,b,W[CHI.index(i)] if i in CHI else ZER,F(1,lengths[i]))
            for i,(a,b) in enumerate(EDGES)]

def main():
    exact=tensor(ideal((1,2,2,1,1,2)),4)
    assert exact==STANDARD
    print("Q",*[','.join(map(str,row)) for row in exact])
    print("L occupied extra_E18 reduced_edges L2Gxx L2Gxy")
    for L in (4,5,6,7,8,9,10,11,31,32,33,34,127,128,129,130,511,512,513,514,1024,1025):
        S,path,t=carrier(L)
        all_links,contacts=assemble(L,S)
        assert path<=all_links
        coarse=eliminate_series(contacts)
        A=tensor(coarse,L)
        B=tensor(ideal(t),L)
        for e in [basis(i) for i in range(3)]+[add(basis(i),mul(basis(j),s))
                for i,j in combinations(range(3),2) for s in (-1,1)]:
            assert sum(e[i]*(A[i][j]-B[i][j])*e[j] for i in range(3) for j in range(3))>=0
        # Sanity check only, not a substitute for the all-period proof.
        assert max(abs(L*(A[i][j]-STANDARD[i][j])) for i in range(3) for j in range(3))<64
        if L%4==0:assert A==STANDARD
        print(L,len(S),len(all_links-path),len(coarse),A[0][0],A[0][1])
    print("PASS: exact graph stationary energies and ideal tensor.")

if __name__=="__main__":
    main()
