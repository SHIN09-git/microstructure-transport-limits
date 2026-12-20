from fractions import Fraction as F
from math import isqrt
u=[3,8,15]; C=1; s=1
Z_D=F(2); Z_U=F(5,2); B=Z_U-Z_D
vals = [Z_U-B*F(2,1+isqrt(1+x)) for x in u]
assert vals==[F(13,6),F(9,4),F(23,10)]
R=(vals[1]-vals[0])/(vals[2]-vals[1])
assert R==F(5,3)
for G,K,c,kappa in [(F(3,2),F(5,2),F(2,9),F(4,9)),(F(2),F(4,3),F(3,4),F(1))]:
    alpha=F(1); M=G/(1-Z_D/(2*G)); beta=(1-Z_U/(2*G))/(1-Z_D/(2*G)); S=alpha**2/(M*(1-beta))
    assert K==M-4*G/3 and c==beta*S and kappa==s*S/C
    lateral=1-vals[0]/(2*G)
    assert G==vals[0]/(2*(1-lateral))
    flux_normalized=2*alpha*G/M
    assert flux_normalized*M/(2*G)==alpha
    T=2*G-Z_D; A=c/(2*alpha**2)
    assert T**2/(T+A*(T+Z_D)**2)==B
    print("reconstructed G,K,c,kappa:",G,K,c,kappa,"; lateral, scaled flux:",lateral,flux_normalized)
print("three impedances:",*vals,"; increment ratio:",R)
print("PASS")
