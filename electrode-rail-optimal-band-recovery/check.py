from fractions import Fraction as F
from math import prod
for N in (2,4,6):
    M=4*N
    x=[F(1,j*j) for j in range(1,M+1)]
    q=[F(1,2)+F(i,2*M) for i in range(M)]
    den=lambda z:prod(1+w*z for w in q)
    n=N-1
    P=lambda z:den(x[n])*prod((z-y)/(x[n]-y) for j,y in enumerate(x) if j!=n)
    c=[P(-1/w)/prod(1-v/w for j,v in enumerate(q) if i!=j) for i,w in enumerate(q)]
    R=lambda z:sum(a/(1+v*z) for a,v in zip(c,q))
    assert all(R(u)==int(j==n) for j,u in enumerate(x))
    xt=F(1,(M+1)**2)
    bound=den(x[n])*prod(u/abs(x[n]-u) for j,u in enumerate(x) if j!=n)
    assert abs(R(xt))<=bound
    data=[sum(F(1,j**3)/(1+w*F(1,j*j)) for j in range(1,2*M+1)) for w in q]
    a_est=sum(z*v for z,v in zip(c,data))
    assert abs(a_est-F(1,N**3))<=bound*sum(F(1,j**3) for j in range(M+1,2*M+1))
    print('target',N,'readings',M,'tail-filter upper diagnostic',f'{float(bound):.6g}','noise weight sum',f'{float(sum(abs(a) for a in c)):.6g}')
