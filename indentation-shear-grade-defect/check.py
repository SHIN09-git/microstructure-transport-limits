from fractions import Fraction as F
for lam,mu in [(F(1),F(2)),(F(-1,2),F(1)),(F(7),F(2))]:
 A=(lam+2*mu)/(8*mu*(lam+mu));B=1/(2*mu)
 assert 4*A-B==1/(2*(lam+mu))
 for k,rr,hh,r in [(F(2),F(1,3),F(3,7),F(-2,5)),(F(1,4),F(-2),F(3,2),F(1))]:
    zz=-k*(rr+hh);xx=k*(rr+hh)+2*r;sh=k*(hh-rr)
    de=xx*zz-sh*sh
    e=A*(xx+zz)**2-B*de
    rsp=-k*rr-r;hsp=k*hh+r
    assert e==B*(rsp**2+(k*rr)**2+hsp**2+(k*hh)**2)+(4*A-2*B)*r*r
print('exact sagittal–anti-plane energy decomposition and coefficient check: PASS')
