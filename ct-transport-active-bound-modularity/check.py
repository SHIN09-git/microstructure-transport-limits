from fractions import Fraction as F
from itertools import product
N=4
V=[(i,j) for i in range(N) for j in range(N)]
E=[(u,v) for u in V for v in [(u[0]+1,u[1]),(u[0],u[1]+1)] if v in V]
targets=[(1,1),(2,2),(1,3)]
known={u:int((u[0]*3+u[1])%5<2) for u in V if u not in targets}
def weights(bits):
    p={**known,**dict(zip(targets,bits))}
    r={u:F(1) if x else F(9) for u,x in p.items()}
    return [2/(r[u]+r[v]) for u,v in E]
def solve(g):
    fixed={u:F(int(u[0]==N-1)) for u in V if u[0] in (0,N-1)}
    interior=[u for u in V if u not in fixed]; z={u:j for j,u in enumerate(interior)}
    mat=[[F(0) for _ in range(len(z)+1)] for u in z]
    for (a,b),w in zip(E,g):
        for u,v in ((a,b),(b,a)):
            if u in z:
                i=z[u];mat[i][i]+=w
                if v in z:mat[i][z[v]]-=w
                else:mat[i][-1]+=w*fixed[v]
    for i,row in enumerate(mat):
        d=row[i];assert d>0
        mat[i]=[v/d for v in row]
        for j in range(len(z)):
            if i==j:continue
            x=mat[j][i]
            mat[j]=[u-x*v for u,v in zip(mat[j],mat[i])]
    p={**fixed,**{u:mat[j][-1] for u,j in z.items()}}
    dif=[p[b]-p[a] for a,b in E]
    C=sum(w*d*d for w,d in zip(g,dif))
    return C,dif,[w*d/C for w,d in zip(g,dif)]

lo=weights([0]*3);hi=weights([1]*3)
L,_,j=solve(lo);U,v,_=solve(hi)
assert all(sum((flow if n==a else -flow if n==b else 0) for (a,b),flow in zip(E,j))==0 for n in V if n[0] not in (0,3))
def loss(a,b,V):return sum((x-y)*v*v for x,y,v in zip(a,b,V))
aa=[];bb=[]
for k,u in enumerate(targets):
    low=[0]*3;high=[1]*3
    low[k]=1;high[k]=0
    aa.append(loss(hi,weights(high),v))
    bb.append(loss([1/x for x in lo],[1/x for x in weights(low)],j))
claim=sum(min(a,L*L*b) for a,b in zip(aa,bb))
assert claim>0
for par in product((0,1),repeat=3):
    C,_,_=solve(weights(par))
    lower=1/(1/L-sum(b for bit,b in zip(par,bb) if bit))
    upper=U-sum(a for bit,a in zip(par,aa) if not bit)
    assert L<=lower<=C<=upper<=U
    assert U-L-(upper-lower)>=claim
print("all eight outcomes obey exact trial brackets and positive outcome-independent minimum improvement")
print("PASS")
