from itertools import product
from collections import deque
from fractions import Fraction as F
from math import prod
N0=12;M=3
roles=tuple(map(int,"300111111200232200200212213"))
sgn=tuple(1 if v=="+" else -1 for v in "--+--+++---+-++++-++-++----")
P=list(product(range(N0),repeat=3));N=len(P)
I={p:i for i,p in enumerate(P)}
Q=10**9
U0=tuple(tuple(int(d==j) for d in range(3)) for j in range(3))
def add(p,t):return tuple((a+b)%N0 for a,b in zip(p,t))
def f(p):
    x,y,z=p
    a=x%M+M*(y%M)+M*M*(z%M)
    d=roles[a]
    hi=p[d]<N0//2 if d<3 else sum(v//M for v in p)%2==0
    return sgn[a]*(1 if hi else -1)
sign=[f(p) for p in P]
assert len(roles)==len(sgn)==M**3 and set(roles)=={0,1,2,3}
assert sum(sign)==0
assert all(f((z,x,y))==f((x,y,z)) for x,y,z in P)
E=[tuple(a if j==d else 0 for j in range(3)) for d in range(3) for a in (1,3)]+[(2,)*3]
sums={(0,0,0)}
for k in range(1,8):
    sums={tuple((a+b)%4 for a,b in zip(u,v)) for u in sums for v in E}
    if k%2:assert ((0,0,0) in sums)==(k==7)
offsets=[(0,0,0),(6,8,2),(11,2,8),(11,6,6),(3,9,5),(3,2,6),(11,10,1)]
odd=sum(prod(f(add(x,t)) for t in offsets) for x in P)
assert F(odd,64*N)==F(1,1728)

def graph_lift(which,edges):
    adj=[[] for _ in P]
    for k,(i,j,d) in enumerate(edges):
        if sign[i]==sign[j]==which:
            adj[i].append((j,k,d,1))
            adj[j].append((i,k,-d,-1))
    lift={};par={};part={};order=[];roots=[];wind=False
    for s in range(N):
        if s in lift or sign[s]!=which:continue
        q=deque([s]);lift[s]=0;part[s]=len(roots);roots.append(s)
        while q:
            i=q.popleft();order.append(i)
            for j,k,d,a in adj[i]:
                if j not in lift:
                    lift[j]=lift[i]+d;part[j]=part[i];par[j]=(i,k,a);q.append(j)
                else:
                    assert (lift[i]+d-lift[j])%N0==0
                    if lift[i]+d!=lift[j]:wind=True
    return lift,par,part,order,roots,wind

def approximate(n,weighted,roots):
    rhs=[0]*n
    adj=[{} for _ in range(n)]
    deg=[0]*n
    for i,j,d,c in weighted:
        if i==j:continue
        adj[i][j]=adj[i].get(j,0)+c
        adj[j][i]=adj[j].get(i,0)+c
        deg[i]+=c;deg[j]+=c
        rhs[i]+=c*d;rhs[j]-=c*d
    v=[0.0]*n
    rows=[(i,tuple(adj[i].items()),deg[i],rhs[i]) for i in range(n) if deg[i] and i not in roots]
    for _ in range(3400):
        for i,ad,w,b in rows:
            v[i]+=1.55*((b+sum(c*v[j] for j,c in ad))/w-v[i])
    return v

def certify(e):
    edges=[(i,I[add(p,v)],e[d]) for i,p in enumerate(P) for d,v in enumerate(U0)]
    vA,pA,partA,oA,rA,wA=graph_lift(1,edges)
    vB,pB,partB,oB,rB,wB=graph_lift(-1,edges)
    assert wA and not wB
    weighted=[(i,j,d,1) for (i,j,d) in edges if i in vA and j in vA]
    u=approximate(N,weighted,set(rA))
    q=[round(Q*(d+u[j]-u[i])) if i in vA and j in vA else 0 for i,j,d in edges]
    def diver(q):
        net=[0]*N
        for z,(i,j,d) in zip(q,edges):
            net[i]-=z;net[j]+=z
        return net
    net=diver(q)
    for i in reversed(oA):
        if i not in pA:continue
        j,k,a=pA[i]
        q[k]-=a*net[i];net[j]+=net[i]
    assert diver(q)==[0]*N
    LA=F(sum(2*Q*d*z-z*z for z,(i,j,d) in zip(q,edges)),N*Q*Q)
    part=dict(partB);p0=len(rB)
    for i in range(N):
        if i not in part:part[i]=p0;p0+=1
    v=[-vB.get(i,0) for i in range(N)];weighted=[]
    for i,j,d in edges:
        t=d+v[j]-v[i]
        if i in vB and j in vB:assert t==0 and part[i]==part[j]
        else:weighted.append((part[i],part[j],t,2 if (i in vB or j in vB) else 1))
    w=[round(Q*z) for z in approximate(p0,weighted,{0})]
    UB=F(sum(c*(Q*t+w[j]-w[i])**2 for i,j,t,c in weighted),N*Q*Q)
    norms=sum(a*a for a in e)
    return LA/norms,UB/norms

if __name__=="__main__":
    print("Cyclic symmetry exact; 12^3 sites; through-six equality; chosen seventh-word difference 1/1728.")
    for e,L0,U0c in (((1,1,1),F(709,100000),F(4329,100)),
                    ((1,-1,0),F(1475,1000000),F(2222,100))):
        L,U=certify(e)
        assert L>L0 and U<U0c
        s=F(1,200000);lam=F(1,100000)
        assert L0+lam>12*(U0c*s+lam)
        assert L0>60*U0c*F(1,1000000)
        print(f"eigenload {e}: A > {float(L0):.6f}; B < {float(U0c):.2f}*s (normalized by |e|^2), exact certificate")
    print("Uniform directional ratio margin >12 at s=1/200000 and lambda=1/100000, >60 at s=1/1000000 and lambda=0.")
