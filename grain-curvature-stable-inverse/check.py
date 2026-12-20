from fractions import Fraction as Q
for a,b,d in [(Q(3,2),Q(1,3),Q(4,3)),(Q(1),Q(0),Q(5,3))]:
    det=a*d-b*b
    assert det>0
    for u,v in [(Q(1,3),Q(-2,5)),(Q(5),Q(8))]:
        y=b*u-a*v
        z=d*u-b*v
        assert (-b*y+a*z)/det==u and (-d*y+b*z)/det==v
for j in (4,16,128):
    N=j*j
    h=Q(1,j)
    assert N*h**4==Q(1,N)
for ell in range(0,42,2):
    v=2-ell*(ell+1)
    assert v and Q(1+ell*(ell+1),abs(v))<=Q(7,4)
print('exact mobility matrix, even spherical spectrum and angular-budget balance: PASS')
