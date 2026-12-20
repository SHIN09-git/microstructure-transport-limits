from fractions import Fraction as F
def null(A):
    a=[list(r) for r in A]; m=len(a); n=len(a[0]); r=0; piv=[]
    for j in range(n):
        i=next((i for i in range(r,m) if a[i][j]),None)
        if i is None: continue
        a[r],a[i]=a[i],a[r]; s=a[r][j]; a[r]=[x/s for x in a[r]]
        for i in range(m):
            if i!=r:
                s=a[i][j]; a[i]=[u-s*v for u,v in zip(a[i],a[r])]
        piv.append(j); r+=1
        if r==m:break
    j=next((j for j in range(n) if j not in piv),None)
    if j is None:return None
    x=[F(0)]*n; x[j]=1
    for i,p in enumerate(piv): x[p]=-a[i][j]
    return x
M=6; nodes=[F(1)+F(i,M-1) for i in range(M)]
A=[[F(1)]*M]+[[x/(x+n*n) for x in nodes] for n in (1,2)]
v=[F(0)]*M
for _ in range(M):
    free=[i for i,x in enumerate(v) if abs(x)<1]
    if not free:break
    z=null([[r[i] for i in free] for r in A])
    if z is None:break
    step=min((F(1 if w>0 else -1)-v[i])/w for i,w in zip(free,z) if w)
    for i,w in zip(free,z):v[i]+=step*w
assert all(sum(a*b for a,b in zip(r,v))==0 for r in A)
assert sum(abs(x)==1 for x in v)>=3
TV=sum(map(abs,v))/M
W=sum(abs(sum(v[:j])*2/M) for j in range(1,M))*(nodes[1]-nodes[0])
assert TV>=F(1,2) and W>=TV*(nodes[1]-nodes[0])
print('six-grid matched-transcript pair has exact TV',TV,'and W1',W)
