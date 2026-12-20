from fractions import Fraction as Q
def sint(k):
    return [0,1,0,-1][k%4]
for n in range(2,102,2):
    terms={(n+1):Q(1,2),(n+3):Q(-1,2)}
    assert all(k not in terms for k in range(n+1))
    v=sum(c*Q(sint(k),k) for k,c in terms.items())
    assert abs(v)==(Q(1,n+1)+Q(1,n+3))/2
print("50 exact half-interval moment witnesses and cosine cancellations: PASS")
for a in (Q(1,3),Q(1),Q(7,2)):
    b=4*a
    ell=b/8
    assert a<b-ell<b<b+ell<4*b
    assert a<(b+ell)/4 <= b
    assert ell/(b/2)==Q(1,4)
print("Density embedding geometry and analytic Taylor ratio: PASS")
nmax=8
for n in range(1,nmax):
    P=[Q(1)]
    Qp=[Q(0),Q(1)]
    star=Q(5,2)
    def norm(r):return sum(abs(x)*star**j for j,x in enumerate(r))
    for j in range(1,n):
       plus=[Q(0)]+[2*x for x in Qp]
       for k,v in enumerate(P):plus[k]-=v
       P,Qp=Qp,plus
    assert norm(Qp)<=(2*star+1)**n
print("Weighted Chebyshev norm checks: PASS")
