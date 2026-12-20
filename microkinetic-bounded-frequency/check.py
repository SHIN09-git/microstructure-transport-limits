from fractions import Fraction as F
def ad(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[0],-a[1])
def sub(a,b):return ad(a,neg(b))
def mu(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def div(a,b):
    k=b[0]*b[0]+b[1]*b[1]
    return ((a[0]*b[0]+a[1]*b[1])/k,(a[1]*b[0]-a[0]*b[1])/k)
def re(a):return (F(a),F(0))
def solve(A,b):
    n=len(b)
    for i in range(n):
        idx=next(j for j in range(i,n) if A[j][i]!=re(0))
        A[i],A[idx]=A[idx],A[i];b[i],b[idx]=b[idx],b[i]
        v=A[i][i]
        A[i]=[div(x,v) for x in A[i]];b[i]=div(b[i],v)
        for j in range(n):
            if j==i:continue
            v=A[j][i]
            A[j]=[sub(x,mu(v,y)) for x,y in zip(A[j],A[i])]
            b[j]=sub(b[j],mu(v,b[i]))
    a=re(0)
    for x in b:a=ad(a,x)
    return a
def Y(a,b,p,o):
    z=(F(0),F(o))
    n=len(a)
    S=[[re(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        S[i][i]=ad(z,re(a[i]));S[i][p[i]]=re(-a[i])
    return solve(S,[mu(z,re(t)) for t in b])
a=[F(1),F(2),F(5)];b=[0,1,3]
p=[2,0,1];q=[1,2,0]
C=F(17,3)
def W(omega,cap,p=p):
    y=Y(a,b,p,omega)
    return -omega*(y[1]+omega*cap)
def est(O,cap):
    return (4*W(O,cap)-W(2*O,cap))/3
exact=sum(a[i]*(b[p[i]]-b[i]) for i in range(3))
for O in [20,100,500]:
    H=est(O,C)
    assert H==est(O,F(0))
    assert abs(H-exact)<F(20000,O**2)
    print(O,round(float(H),9))
assert exact==-9
for o in [1,2,4]:
    assert Y(a,b,p,o)!=Y(a,b,q,o)
    z=(F(0),F(o)); z2=mu(z,z); z3=mu(z2,z)
    P=re(1)
    for w in a:P=mu(P,ad(z,re(w)))
    assert sub(P,re(10))==ad(ad(z3,mu(re(8),z2)),mu(re(17),z))
print("capacitive cancellation and rational denominator verified")
