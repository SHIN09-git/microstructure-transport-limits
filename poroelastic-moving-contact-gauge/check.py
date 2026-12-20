from fractions import Fraction as F
fixed_alpha=[(F(1),F(3,2),F(5,2),F(2,9),F(4,9)),(F(1),F(2),F(4,3),F(3,4),F(1))]
joint=[fixed_alpha[1],(F(3,4),F(3),F(1,2),F(7,8),F(1))]
def groups(row):
    a,G,K,c,kap=row; M=K+4*G/3; S=c+a*a/M; J=a*G/M
    Zu=2*G*(1-G*c/(M*S)); Zd=Zu-2*J*J/S
    return (Zd,Zu,S/kap),(Zu,J,S,kap)
assert all(groups(r)[0]==(2,F(5,2),1) for r in fixed_alpha)
assert all(groups(r)[1]==(F(5,2),F(1,2),1,1) for r in joint)
# A prescribed corrected trace may be decomposed into independent causal modes.
# Coefficients at each positive Laplace parameter are those before closure.
for k,m in [(1,2),(2,3),(3,5)]:
    s=m*m-k*k; Zd,Zu,tau=groups(fixed_alpha[0])[0]
    assert (m*m-k*k)==s*tau
    coeff=(-Zu*k,-2*(Zu-Zd)*F(k,m+k))
    for r in fixed_alpha:
        d,u,t=groups(r)[0]
        assert (-u*k,-2*(u-d)*F(k,m+k))==coeff
print("fixed-alpha normal and joint physical-pressure invariants verified")
print("PASS")
