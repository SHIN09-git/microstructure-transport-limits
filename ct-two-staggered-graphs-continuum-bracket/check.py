from fractions import Fraction as F
def network(vertices,edges,ends):
    fixed=dict(ends);iv=[v for v in vertices if v not in fixed]
    idx={v:i for i,v in enumerate(iv)};n=len(iv)
    a=[[F(0)]*(n+1) for _ in iv]
    for u,v,g in edges:
        for x,y in ((u,v),(v,u)):
            if x not in idx: continue
            i=idx[x]; a[i][i]+=g
            if y in idx:a[i][idx[y]]-=g
            else:a[i][-1]+=g*fixed[y]
    for i in range(n):
        x=a[i][i];assert x>0
        a[i]=[z/x for z in a[i]]
        for j in range(i+1,n):
            z=a[j][i]
            a[j]=[u-z*v for u,v in zip(a[j],a[i])]
    for i in range(n-1,-1,-1):
        fixed[iv[i]]=a[i][-1]-sum(a[i][j]*fixed[iv[j]] for j in range(i+1,n))
    return sum(g*(fixed[u]-fixed[v])**2 for u,v,g in edges)
def bounds(im,m):
    u=[[F(im[i//m][j//m]) for j in range(len(im[0])*m)] for i in range(len(im)*m)]
    n,k=len(u),len(u[0])
    vv=[(i,j) for i in range(n) for j in range(k)]
    E=[]
    for i,j in vv:
        for x,y in [(i+1,j),(i,j+1)]:
            if x<n and y<k:E.append(((i,j),(x,y),2/(1/u[i][j]+1/u[x][y])))
        if i==0:E.append(((-1,-1),(i,j),2*u[i][j]))
        if i==n-1:E.append(((n,k),(i,j),2*u[i][j]))
    L=network(vv+[(-1,-1),(n,k)],E,{(-1,-1):F(0),(n,k):F(1)})
    verts=[(i,j) for i in range(n+1) for j in range(k+1)];ee=[]
    for i,j in vv:
        for dx,dy,ex,ey in [(0,0,1,0),(0,1,1,1),(0,0,0,1),(1,0,1,1)]:
            ee.append(((i+dx,j+dy),(i+ex,j+ey),u[i][j]/2))
    U=network(verts,ee,{(i,j):F(i==n) for i,j in verts if i in (0,n)})
    return L,U
for mask in ([[1,5],[3,2]],[[1,1],[5,5]],[[1,5],[5,1]]):
    l,u=bounds(mask,1);L,U=bounds(mask,2)
    assert l<=L<=U<=u
    if mask[0][0]==mask[0][1] and mask[1][0]==mask[1][1]:assert l==L==U==u
    print("nested exact staggered-graph bounds pass")
print("PASS")
