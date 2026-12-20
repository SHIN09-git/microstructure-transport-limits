
from fractions import Fraction as F

def elastic(K,G,beta2,chi,S):
    H=K+4*G/3
    B=9*K*beta2
    Dlt=12*K*G*beta2/H
    L=chi+Dlt
    M= -9*K*K*beta2/H*(4*G-S)/(3*K+S)
    shift=B*S/(3*K+S)
    assert L+M==chi+shift
    return L,chi+shift,B, Dlt
a=(F(2),F(3,2),F(1,9))
b=(F(4),F(9,7),F(5,54))
chi=F(1)
for S in (F(0),F(3)):
    A=elastic(*a,chi,S)
    B=elastic(*b,chi,S)
    assert A[:2]==B[:2]
    print(f"clamp {S}: both exact aliases have L={A[0]} and equilibrium slope={A[1]}")
A=elastic(*a,chi,F(6));B=elastic(*b,chi,F(6))
assert A[1]==2 and B[1]==F(19,9)
print("second nonzero clamp separates aliases:",A[1],"versus",B[1])
for params in [a,b]:
    d1=elastic(*params,chi,F(3))[1]-chi
    d2=elastic(*params,chi,F(6))[1]-chi
    B=1/((6/d2-3/d1)/3)
    K=(B*3/d1-3)/3
    L=elastic(*params,chi,F(3))[0]
    G=(3*K/4)*(L-chi)/(B-(L-chi))
    assert (K,G,B/(9*K))==params
R=F(2); L=F(2); chiS=F(5,3); h0=F(1); h1=(3*chiS-2*L)/R
assert h1==F(1,2) and ((3*chiS-R*h1)/(2*h0))**2==4
print("two clamp inversion and one-clamp impedance coefficients: exact")
