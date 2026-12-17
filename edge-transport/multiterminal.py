#!/usr/bin/env python3
"""Exact multi-terminal local matrices and a genuine 3D prism example.

Python 3.10+, SymPy 1.14 tested. The finite network is evaluated after the
analytic continuum theorem; this script does not approximate the PDE.
"""
from collections import defaultdict, deque
from functools import cmp_to_key
from itertools import combinations, product
import sympy as S
from sympy.polys.matrices import DomainMatrix
K=S.QQ.algebraic_field(S.sqrt(2))

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
F=S.Rational
L=2
RT=S.sqrt(2)
ZERO=(0,0,0)
AXES=((1,0,0),(0,1,0),(0,0,1))
def dot(a,b): return sum(x*y for x,y in zip(a,b))

def matrices():
    Q=S.Matrix([[F(1,2)*(1+RT),-F(1,2),F(1,2)*(1-RT),-F(1,2)]])
    row=list(Q)
    Q=S.Matrix(4,4,lambda i,j:row[(j-i)%4])
    C=S.Matrix(4,4,lambda i,j:2 if i==j else -1 if (i-j)%4 in (1,3) else 0)
    assert (Q*Q-C).applyfunc(S.simplify)==S.zeros(4)
    assert Q*S.ones(4,1)==S.zeros(4,1)
    assert all(-Q[i,j]>0 for i,j in combinations(range(4),2))
    for (t1,t2,u1,u2) in [(3,3,3,3),(1,3,2,4),(2,2,4,4)]:
        # All angular widths may be scaled together. E.g. last row
        # theta_i=pi/3, phi_i=2pi/3, normalized by pi/6.
        mu=S.sqrt((1/F(u1)+1/F(u2))*F(t1*t2,t1+t2))
        Q=S.Matrix([[mu,-mu],[-mu,mu]])
        M=S.diag(t1,t2)
        assert (Q*M.inv()*Q).applyfunc(S.simplify)==(1/F(u1)+1/F(u2))*S.Matrix([[1,-1],[-1,1]])
    assert mu==RT/2

def tris(i,j):
    C=[(i,j),(i+1,j),(i,j+1),(i+1,j+1)]
    evens=[p for p in C if sum(p)%2==0]
    odds=[p for p in C if sum(p)%2==1]
    assert (len(odds),len(evens))==(2,2)
    return tuple(tuple([*evens,v]) for v in sorted(odds))

def tri_high(i,j,q,k):
    ox,oy=tris(i,j)[q][-1]
    return ((2*i+1-2*ox)*(2*j+1-2*oy)*(-1 if (ox+k)%2 else 1))>0

def triangles_incident(points):
    x,y=points[0]
    return [(i,j,q) for i in (x-1,x) for j in (y-1,y) for q,r in enumerate(tris(i,j))
            if set(points).issubset(r)]

def half(a):return (a[1]<0 or (a[1]==0 and a[0]<0))
def polar_cmp(a,b):
    if half(a)!=half(b):return 1 if half(a) else -1
    w=a[0]*b[1]-a[1]*b[0]
    return -1 if w>0 else 1 if w<0 else 0

def circ_order(tr,v):
    def direction(t):
        coords=tris(*t[:2])[t[2]]
        return tuple(sum(q[a] for q in coords)-3*v[a] for a in (0,1))
    return sorted(tr,key=cmp_to_key(lambda a,b:polar_cmp(direction(a),direction(b))))

def reduce_vertex(i,j,q,k): return (i%L,j%L,q,k%L)

def network(nearest_only=False):
    nodes=[(i,j,q,k) for i,j,q,k in product(range(L),repeat=4) if tri_high(i,j,q,k)]
    node_id={p:i for i,p in enumerate(nodes)}
    ed=[]; counts=defaultdict(int)
    def link(a,b,w,ax):
        ar,br=reduce_vertex(*a),reduce_vertex(*b)
        ds=tuple((b[r]-br[r])-(a[r]-ar[r]) for r in (0,1,3))
        ed.append((node_id[ar],node_id[br],ds,w))
        counts[ax]+=1
    for i,j,k in product(range(L),repeat=3):
        # Vertical junction, full cyclic list, includes 8 sectors at even
        # planar parity and 4 at odd parity.
        cyc=circ_order(triangles_incident([(i,j)]),(i,j))
        assert len(cyc)==(4 if (i+j)%2 else 8)
        state=[tri_high(*t,k) for t in cyc]
        assert all(a!=b for a,b in zip(state,state[1:]+state[:1]))
        h=[(*t,k) for t,s in zip(cyc,state) if s]
        if len(h)==2:
            link(*h,F(1),"vertical 2")
        else:
            assert len(h)==4
            for p,q in combinations(range(4),2):
                if (q-p)%2:
                    link(h[p],h[q],F(1,2),"vertical 4 nearest")
                elif not nearest_only:
                    link(h[p],h[q],(RT-1)/2,"vertical 4 opposite")
        # Horizontal original sides and the one even-corner diagonal.
        endpoints=[((i,j),(i+1,j)),((i,j),(i,j+1)),tris(i,j)[0][:2]]
        for ep in endpoints:
            ts=triangles_incident(ep)
            assert len(ts)==2 and ts[0]!=ts[1]
            h=[(*t,k0) for t in ts for k0 in (k-1,k) if tri_high(*t,k0)]
            assert len(h)==2 and h[0][-1]!=h[1][-1]
            Lsq=sum((ep[1][r]-ep[0][r])**2 for r in (0,1))
            link(*h,S.sqrt(Lsq),"horizontal")
    assert len(nodes)==8
    return nodes,ed,dict(counts)

def graph_minimum(nodes,ed,e):
    n=len(nodes)
    A=S.zeros(n);b=S.zeros(n,1)
    adj=defaultdict(set)
    for u,v,d,w in ed:
        s=dot(d,e)
        A[u,u]+=w;A[v,v]+=w;A[u,v]-=w;A[v,u]-=w
        b[u]+=w*s;b[v]-=w*s
        adj[u].add(v);adj[v].add(u)
    reached={0};q=deque([0])
    while q:
        x=q.popleft()
        y=adj[x]-reached
        reached.update(y);q.extend(sorted(y))
    assert len(reached)==n
    lhs=DomainMatrix.from_Matrix(A[1:,1:]).convert_to(K)
    rhs=DomainMatrix.from_Matrix(b[1:,:]).convert_to(K)
    x=S.Matrix([0,*lhs.lu_solve(rhs).to_Matrix()])
    assert (A*x-b).applyfunc(S.simplify)==S.zeros(n,1)
    val=sum(w*(x[v]-x[u]+dot(e,d))**2 for u,v,d,w in ed)/L**3
    return S.simplify(S.radsimp(val))

def main():
    matrices()
    nodes,ed,counts=network()
    print("8 high prism nodes; exact contact counts:",counts)
    comp=[graph_minimum(nodes,ed,e) for e in AXES]
    x,y,z=AXES
    cross=[S.simplify((graph_minimum(nodes,ed,tuple(u+v for u,v in zip(a,b)))-comp[i]-comp[j])/2)
           for i,j in combinations(range(3),2) for a,b in [(AXES[i],AXES[j])]]
    print("exact diagonal", list(map(str,comp)))
    print("exact off-diagonal", list(map(str,cross)))
    assert comp==[3-RT,3-RT,2+RT] and cross==[0,0,0]
    _,trunc,c2=network(nearest_only=True)
    print("omitting opposite-terminal couplings:", [str(graph_minimum(nodes,trunc,e)) for e in AXES],c2)
    assert S.simplify((comp[0]-graph_minimum(nodes,trunc,x))/comp[0])>F(3,20)
    assert comp[1]>graph_minimum(nodes,trunc,y)
    assert comp[2]==graph_minimum(nodes,trunc,z)
    print("PASS: rational/radical prism network, not a continuum numerical experiment.")

if __name__=="__main__": main()
