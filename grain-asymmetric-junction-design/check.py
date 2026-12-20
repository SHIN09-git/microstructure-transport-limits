from math import cos,sin,pi
from cmath import exp
for m in (1,2,4):
    d=2*m
    theta=2**(1/(d+1))
    v=[(1/3 if j%2 else 2/3)+(theta**j-1)/100 for j in range(1,d+1)]
    for j in range(0,d,2):
        delta1,delta2=2*pi*v[j],2*pi*v[j+1]
        a1,a2=-sin(delta2),sin(delta1)
        a0=-a1*cos(delta1)-a2*cos(delta2)
        b1,b2=a1*exp(1j*delta1),a2*exp(1j*delta2)
        assert a0>0 and a1>0 and a2>0 and abs(a0+b1+b2)<1e-14
        assert abs(b1*b2.conjugate()-b2*b1.conjugate())>.5
        for n in (2,4,6,72):
            wminus=a0+b1*exp(-1j*n*delta1)+b2*exp(-1j*n*delta2)
            o1,o2=exp(1j*n*delta1)-1,exp(1j*n*delta2)-1
            assert abs(wminus.conjugate()-b1.conjugate()*o1-b2.conjugate()*o2)<1e-14
print('strict asymmetric triangles and paired independent angular shifts: PASS')
