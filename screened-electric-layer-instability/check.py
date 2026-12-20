from math import prod
N=9
def mm(A,B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2))
                       for j in range(2)) for i in range(2))
Z=((0,0),(0,0)); I=((1,0),(0,1))
def add(A,B):
    return tuple(tuple(A[i][j]+B[i][j] for j in range(2)) for i in range(2))
def polynomial_product(A,B):
    out=[]
    for j in range(N):
        m=Z
        for i in range(j+1):
            m=add(m,mm(A[i],B[j-i]))
        out.append(m)
    return tuple(out)
A=(I,((0,1),(0,0)))+(Z,)*(N-2)
B=(I,((0,0),(1,0)))+(Z,)*(N-2)
for n in range(7):
    j=next(i for i in range(N) if A[i]!=B[i])
    assert j==n+1
    wa=[(-1)**p.bit_count() for p in range(2**n)]
    assert all(sum(z*p**i for p,z in enumerate(wa))==0 for i in range(n))
    assert sum(z*p**n for p,z in enumerate(wa))==(-1)**n*prod(2**j for j in range(n))*prod(range(1,n+1))
    print('generation',n,'first transfer coefficient',j,'first differing depth moment',n)
    A,B=polynomial_product(B,A),polynomial_product(A,B)
