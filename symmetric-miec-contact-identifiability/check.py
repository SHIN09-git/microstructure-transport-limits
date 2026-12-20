from fractions import Fraction as F
def invariants(S,t,Q,a,c):
    A=S*t*(1-t)
    return Q*a*(1-a),A/c,(a-t)**2/A,1/(A*Q)
S=F(4); t=F(1,4); a=F(1,2)
Rp,D,g,u=invariants(S,t,F(4),a,F(3))
assert (Rp,D,g,u)==(1,F(1,4),F(1,12),F(1,3))
L=F(1); B=1/(2*g*F(1,2)); J0=u/(2*g); invdc=J0+1/(g*L)
assert (B,J0,invdc)==(12,2,14)
assert 1/(L*(invdc-J0))==g
gamma=g*S; r=Rp*u*S
assert gamma==F(1,3) and r==F(4,3)
assert (r-1+gamma)**2==gamma*(1-2*t)**2/(t*(1-t))
Zinf=lambda L:L/S+2*Rp
assert (Zinf(3)-Zinf(1))/(3-1)==1/S
for tt,cc in [(F(1,4),F(1)),(F(1,10),F(3))]:
    rpp,dd,gg,uu=invariants(S,tt,Rp/(tt*(1-tt)),tt,cc)
    assert rpp==Rp and gg==0
assert invariants(S,F(1,4),Rp/(F(1,4)*F(3,4)),F(1,4),F(1))[1]!=invariants(S,F(1,10),Rp/(F(1,10)*F(9,10)),F(1,10),F(3))[1]
print("exact one-spectrum invariants and two-thickness slope verified")
print("two different ionic fractions and diffusivities: same resistive response for every length")
