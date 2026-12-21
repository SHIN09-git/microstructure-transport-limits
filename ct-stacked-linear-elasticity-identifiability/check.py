from fractions import Fraction as F
from random import Random

rng=Random(1963)
def tr(A):return sum(A[i][i] for i in range(3))
def T(A):return list(map(list,zip(*A)))
def cadd(A,B,c=1):return [[A[i][j]+c*B[i][j] for j in range(3)] for i in range(3)]
def scale(c,A):return [[c*x for x in a] for a in A]
def sq(A):return sum(x*x for r in A for x in r)
for _ in range(160):
    M=[[F(rng.randrange(-9,10),5) for j in range(3)] for i in range(3)]
    E=scale(F(1,2),cadd(M,T(M))); R=scale(F(1,2),cadd(M,T(M),-1))
    lam,mu,s=F(-4,5),F(5,3),F(1,3)
    N=tr(M)**2-sum(M[i][j]*M[j][i] for i in range(3) for j in range(3))
    assert N==tr(E)**2-sq(E)+sq(R)
    assert 2*mu*sq(E)+lam*tr(E)**2+s*N==(2*mu-s)*sq(E)+(lam+s)*tr(E)**2+s*sq(R)
    assert 2*mu*sq(E)+lam*tr(E)**2+s*N>=s*sq(M)
print('exact null-Lagrangian coercivity decompositions',160)
for n in range(1,40):
    f=F(n,40);lam=(F(-1,2),F(3,2));mu=F(3,2);divE=F(2,7)
    A=[x+2*mu for x in lam]
    eff=1/(f/A[0]+(1-f)/A[1])
    d=[eff*divE/x for x in A]
    assert f*d[0]+(1-f)*d[1]==divE
    assert f*lam[0]*d[0]+(1-f)*lam[1]*d[1]==(eff-2*mu)*divE
print('exact constant-shear mean stress identities',39)
for _ in range(40):
    a,b=F(rng.randrange(-10,11),7),F(rng.randrange(-10,11),7)
    E=[[F(0),a/2,b/2],[a/2,F(0),F(0)],[b/2,F(0),F(0)]]
    assert 2*mu*sq(E)+lam[0]*tr(E)**2==mu*(a*a+b*b)
print('exact anti-plane energy checks',40)
print('PASS')
