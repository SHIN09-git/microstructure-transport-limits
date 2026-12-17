#!/usr/bin/env python3
"""Construct sparse rank-three carriers and check torus windings."""
from collections import deque
from itertools import product

EDGES=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
CHI=(3,4,5)
W=((1,0,0),(0,-1,0),(-1,-1,-1))
MOVES=[v for v in product((-1,0,1),repeat=3) if 1<=sum(map(abs,v))<=2]
FACE=[v for v in MOVES if sum(map(abs,v))==1]

def data(L):
    m,r=divmod(L,4)
    if r==0:
        P=[(0,0,0),(m,-m,0),(-2*m,-m,-m),(m,2*m,m)]
    elif r==1:
        P=[(0,0,0),(m,-m,0),(-2*m,-m,-m),(m,2*m+1,m)]
    elif r==2:
        P=[(0,0,0),(m+1,-m-1,0),(-2*m-1,-m-1,-m),(m+1,2*m,m+1)]
    else:
        P=[(0,0,0),(m+1,-m-1,0),(-2*m-1,-m-1,-m-1),(m+1,2*m+2,m)]
    return P,[(a,b,W[CHI.index(i)] if i in CHI else (0,0,0)) for i,(a,b) in enumerate(EDGES)]

def steps(q):
    s=[1 if v>=0 else -1 for v in q]
    u=[abs(v) for v in q]
    a,b,c=sorted(range(3),key=lambda j:-u[j])
    result=[]
    def add(n,i,sg_i=1,j=None,sg_j=1):
        v=tuple(s[k]*sg_i if k==i else s[k]*sg_j if k==j else 0 for k in range(3))
        assert n>=0
        result.extend([v]*n)
    if u[a]>=u[b]+u[c]:
        add(u[b],a,1,b); add(u[c],a,1,c)
        n,r=divmod(u[a]-u[b]-u[c],2)
        add(r,a)
        add(n,a,1,b);add(n,a,1,b,-1)
    else:
        r=sum(u)%2
        add(r,a)
        u[a]-=r
        add((u[a]+u[b]-u[c])//2,a,1,b)
        add((u[a]+u[c]-u[b])//2,a,1,c)
        add((u[b]+u[c]-u[a])//2,b,1,c)
    assert tuple(sum(a) for a in zip(*result))==q if len(result) else not any(q)
    assert len(result)==max(max(map(abs,q)),(sum(map(abs,q))+1)//2)
    return result

def witness(L,patch=None):
    P,E=data(L)
    sites={tuple(v%L for v in p) for p in P}
    paths=[]
    for i,(a,b,w) in enumerate(E):
        q=tuple(y-x+L*z for x,y,z in zip(P[a],P[b],w))
        local=steps(q)
        if patch is not None: local=patch(L,i,local)
        paths.append(local)
        p=P[a]
        for step in local:
            p=tuple(x+y for x,y in zip(p,step))
            sites.add(tuple(v%L for v in p))
        assert p==tuple(y+L*z for y,z in zip(P[b],w))
    assert len(sites)==(9*L+3)//4-2+int(L%4==3)
    return sites,paths

def cyclevectors(S,L,dirs):
    seen={}
    wind=set()
    edges=0
    for x in sorted(S):
        if x in seen: continue
        seen[x]=x
        Q=deque([x])
        while Q:
            a=Q.popleft()
            for p in dirs:
                b=tuple((t+v)%L for t,v in zip(a,p))
                if b not in S: continue
                edges+=1
                lift=tuple(t+v for t,v in zip(seen[a],p))
                if b not in seen:
                    seen[b]=lift
                    Q.append(b)
                    continue
                z=tuple((q-r)//L for q,r in zip(lift,seen[b]))
                if any(z): wind.add(z)
    return wind,edges//2

def rank(V):
    a=None; b=None
    for v in V:
        if not any(v): continue
        if a is None: a=v; continue
        if b is None:
            w=(a[1]*v[2]-a[2]*v[1],a[2]*v[0]-a[0]*v[2],a[0]*v[1]-a[1]*v[0])
            if any(w): b=w
        elif sum(t*u for t,u in zip(b,v)): return 3
    return 2 if b is not None else int(a is not None)

def main():
    pairs=[]
    for L in tuple(range(2,101))+(127,128,129,255,256,257,1023,1024,1025):
        S,t=witness(L)
        wf,ef=cyclevectors(S,L,FACE)
        we,ee=cyclevectors(S,L,MOVES)
        assert rank(we)==3
        if wf: print("face winding",L,wf,ef)
        pairs.append((L,len(S),ef,ee,rank(wf),rank(we)))
    print("L H Eface E18 rface r18")
    for row in pairs: print(*row)
if __name__=="__main__":main()
