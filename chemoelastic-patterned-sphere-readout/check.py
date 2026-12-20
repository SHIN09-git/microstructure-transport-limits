
from fractions import Fraction as F
for K,G,beta,R in [(F(2),F(3,2),F(1,3),F(2)),(F(1,2),F(3),F(2,7),F(1)),(F(7),F(2,5),F(2,9),F(3))]:
    le=K-2*G/3; H=K+4*G/3
    for l in [2,3,4,8]:
        B=2*l*l+4*l+3; Q=K*B+2*G*l*(l-1)/3
        J=(2*l+3)*(l+1)/Q
        C=(l*(2*l+1)*le+(4*l*l-2)*G)/(2*(l-1)*G*Q)
        assert C>0 and J>0
        d=J
        a=(le+G)*d/G-1/G
        b=(d-(l+3)*a)/(2*l)
        a0=-(a+2*l*b)/(2*(l-1))
        assert 2*(l-1)*a0+a+2*l*b==0
        assert G*(2*a+(4*l+2)*b)+(le+G)*d==0
        assert -G*a+(le+G)*d==1
        assert l*a0+a+l*b==C
        d=3*K*beta*B/Q
        a=(le+G)*d/G-3*K*beta/G
        b=(d-(l+3)*a)/(2*l)
        assert G*(2*a+(4*l+2)*b)+(le+G)*d==3*K*beta
        assert -G*a+(le+G)*d-3*K*beta==0
        gamma= -3*K*beta*(d-3*K*beta/H)*(2*l+3)/R
        assert gamma==-18*K*K*beta*beta*G*(l+1)*(l+2)*(2*l+3)/(R*H*Q)
        if l==2:
            Dlt=12*K*G*beta*beta/H
            assert -R*gamma/Dlt==126/(19+4*G/(3*K))
print("unit traction and free eigenstrain polynomials: exact over 12 tests")
L,M,R,l,p,T,gamma = F(2),F(2),F(2),2,F(3),F(1,7),F(-63,20)
D=M*L
Glog=F(l,R)+p*T/D
Z=(L+gamma*T)/(D*Glog+M*gamma*F(l,R)*T)
assert 1/Z==M*F(l,R)+p*T/(L+gamma*T)
assert p/(1/Z-M*F(l,R))==L/T+gamma
print("quadrupole transformed impedance and inverse elastic ratio: exact")
