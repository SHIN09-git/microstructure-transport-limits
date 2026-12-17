from itertools import product
from collections import Counter
from contact_graph import Grid, lift, AXES, add, sub, coefficient, rank

L=4
Q=list(product(range(L),repeat=3))
M=(3241,4382)
def plane(m,x,y):
    return m>>(4*(y%4)+x%4)&1
def wordmask(m,h):
    return sum((plane(m,x+h[0],y+h[1])^int((z+h[2])%4>=2))<<i
               for i,(x,y,z) in enumerate(Q))
H0={m:[wordmask(m,h) for h in Q] for m in M}
TOP=(1<<len(Q))-1
two=[]
for m in M:
    table=[[sum(plane(m,x,y)*plane(m,x+i,y+j)
            for x,y in product(range(L),repeat=2)) for i in range(L)] for j in range(L)]
    two.append(table)
assert two[0]==two[1]==[[6 if i==j==0 else 2 for i in range(4)] for j in range(4)]
print("xy two-point counts:",two[0])
for i,j in product(range(64),repeat=2):
    for s in product((0,1),repeat=3):
        A=[]
        for m in M:
            masks=[H0[m][t]^(0 if b else TOP) for t,b in zip((0,i,j),s)]
            A.append((masks[0]&masks[1]&masks[2]).bit_count())
        assert A[0]==A[1]
print("all 4096 oriented three-point displacements and 8 full binary words agree")
w=[Q.index(t) for t in ((0,1,0),(1,0,0),(1,1,0))]
n=[(H0[m][0]&H0[m][w[0]]&H0[m][w[1]]&H0[m][w[2]]).bit_count() for m in M]
assert n==[4,8]
print("four-point all-high counts",n)
for m in M:
    G=Grid(4,[p for i,p in enumerate(Q) if H0[m][0]>>i&1])
    f=G.faces();e=G.contacts()
    roots,g,p,res=lift(G.h,f)
    r=[coefficient(G,e0) for e0 in AXES]
    print("mask",m,"face components",len(roots),"face/edge winding ranks",rank(res),rank(lift(G.h,f+e)[3]),"scales",r)
    if m==3241:
        assert r[0] is None and all((x,3,z) in G.high for x in range(4) for z in (2,3))
    else:
        assert r==[2,2,2] and rank(res)==0
        C=Counter()
        for u,v,d in e:
            w=add(sub(p[v],p[u]),d)[0]
            a,b=g[u],g[v]
            if a>b:a,b,w=b,a,-w
            C[a,b,w]+=1
        print("quotient:",sorted(C.items()))
        q=(0,0,2,2)
        assert sum(n*(q[b]-q[a]+w)**2 for (a,b,w),n in C.items())==128
