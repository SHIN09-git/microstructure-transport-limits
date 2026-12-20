from fractions import Fraction as F
def null(A):
    A=[r[:] for r in A]; n=len(A[0]); piv=[]
    for j in range(n):
        k=next((i for i in range(len(piv),len(A)) if A[i][j]),None)
        if k is None:continue
        i=len(piv);A[i],A[k]=A[k],A[i]
        z=A[i][j];A[i]=[a/z for a in A[i]]
        for t in range(len(A)):
            if t!=i:
                z=A[t][j]
                if z:A[t]=[a-z*b for a,b in zip(A[t],A[i])]
        piv.append(j)
        if len(piv)==len(A):break
    j=next(j for j in range(n) if j not in piv)
    h=[F(0)]*n;h[j]=F(1)
    for r,i in enumerate(piv):h[i]=-A[r][j]
    return h
for N in (2,3,4):
    j=list(range(N,5*N+3))
    x=[1/(F(n*n)+F(n,n+1)) for n in j]
    base=[F(1,n+1) for n in j]
    left=[F(1,n) for n in j]
    right=[F((-1)**n,n) for n in j]
    A=[[a*t**k for a,t in zip(v,x)] for v in (base,left,right) for k in range(N)]
    A+=[[F(1,n*n) for n in j],[F(1,n**3) for n in j]]
    h=null(A);M=sum(abs(v) for v in h);h=[v/M for v in h]
    assert all(sum(a*b for a,b in zip(r,h))==0 for r in A)
    q=F(1,2)
    for a in (base,left,right):
        T=sum(v*t/(1+q*y) for v,t,y in zip(a,h,x))
        assert abs(T)<(q*max(x))**N/(1-q*max(x))
    print('moment order',N,'three simultaneous channels','available/constraints',len(j),len(A))
