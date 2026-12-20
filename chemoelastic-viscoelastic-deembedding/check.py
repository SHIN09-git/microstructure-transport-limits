from fractions import Fraction as F
a,B,chi,L=map(F,(6,2,1,2))
ap=F(15,2); Bp=a*B/ap; chip=chi+B-Bp
Kp=ap/3; Gp=(3*Kp/4)*(L-chip)/(Bp-L+chip)
bp2=Bp/(9*Kp)
assert (Bp,chip,Gp,bp2)==(F(8,5),F(7,5),F(9,8),F(16,225))
assert chip+Bp*(4*Gp/3)/(Kp+4*Gp/3)==L
S0,Si,k=map(F,(3,5,1))
Y0=B*S0/(a+S0); Yi=B*Si/(a+Si); ke=k*(a+S0)/(a+Si)
assert (Y0,Yi-Y0,ke)==(F(2,3),F(8,33),F(9,11))
for p in (F(1,100),F(1,2),F(1),F(3),F(100)):
    S=S0+(Si-S0)*p/(p+k); Sp=S+a-ap; T=a+S; P=a*B
    assert B*S/(a+S)/p==Y0/p+(Yi-Y0)/(p+ke)
    for s in map(F,(0,1,2,5,100)):
        assert chi+B*(S+s)/(a+S+s)==chip+Bp*(Sp+s)/(ap+Sp+s)
    s1,s2=F(1),F(5)
    d1=P*s1/(T*(T+s1)); d2=P*s2/(T*(T+s2)); q=d1/d2*s2/s1
    assert T==(s2-q*s1)/(q-1) and P==d1*T*(T+s1)/s1
print('effective Maxwell pole: 9/11; static residue: 2/3; Debye residue: 8/33')
print('25 exact same-transfer comparisons at distinct frequencies and additive supports')
print('three spring settings recover a+S and a*B but distinct a,B,G,beta2,chi,S are aliased')
