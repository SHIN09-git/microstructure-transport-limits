from fractions import Fraction as F
from math import isqrt
models=[(F(1),F(2),F(4,3),F(3,4),F(1)),(F(3,4),F(3),F(1,2),F(7,8),F(1))]
k=1; s=3
for alpha,G,K,c,kappa in models:
    M=K+4*G/3; S=c+alpha**2/M; J=alpha*G/M
    ZU=2*G*(1-G*c/(M*S)); ZD=ZU-2*J**2/S
    assert (S,J,ZU,ZD,kappa)==(1,F(1,2),F(5,2),2,1)
    m=isqrt(k*k+s); assert m==2
    surface_stress=-2*J*k/(m+k)
    outward_flux=-kappa*m
    assert surface_stress==-F(1,3) and outward_flux==-2
    Zdmode=ZU-(ZU-ZD)*F(2*k,m+k)
    rho=1-Zdmode/(2*G)
    assert F(3,4)<=alpha<=1
    print("alpha,G,K,c; active stress, flux; drained lateral:",alpha,G,K,c,surface_stress,outward_flux,rho)
print("PASS")
