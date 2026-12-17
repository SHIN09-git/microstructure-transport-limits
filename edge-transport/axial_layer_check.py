#!/usr/bin/env python3
"""Exact weighted-volume checks and scalar layered-edge diagnostics."""
from fractions import Fraction as F
import mpmath as mp
if not __debug__:raise SystemExit("Use assertions.")
mp.mp.dps=70

def zeta(t):
    return 4*t**3 if t<=F(1,2) else 1-4*(1-t)**3
def inv_z(u):
    u=mp.mpf(u.numerator)/u.denominator if isinstance(u,F) else mp.mpf(u)
    if u>mp.mpf('0.5'):return 1-inv_z(1-u)
    return mp.root(u/4,3)
def alpha(eta,T,b):
    e=mp.sqrt(eta)
    mu=e*mp.sqrt(1+eta/3)
    p=(4/mp.pi)*e/mp.sqrt(1+eta/3)
    beta=2*b/mp.sqrt(3)
    h=mp.tanh(p*T)
    return mu*(beta+mu*h)/(mu+beta*h)
def main():
    r=F(1,3)
    assert zeta((1+r)/2)-zeta((1-r)/2)==1-(1-r)**3==F(19,27)
    f=F(1,4)
    print("n exact_R2_weighted_fraction numerical_axial_length_fraction")
    for n in (1,4,16,64,256,1024):
        bands=[(F(j,n),(j+f)/n) for j in range(n)]
        mass=sum(v-u for u,v in bands);assert mass==f
        ell=sum(inv_z(v)-inv_z(u) for u,v in bands)
        print(n,mass,mp.nstr(ell,12))
    print("T duty_f coarse/fine diagnostic scaled by 3/f")
    for n in (32,256,2048,16384,131072):
        T=mp.mpf(n);eta=mp.exp(-T);f=T**(-mp.mpf(1)/3)
        ell=1-mp.root(1-f,3)
        a=(1-ell)*alpha(eta,T,eta)+ell*alpha(eta,T,1)
        b=alpha(eta,T,f+(1-f)*eta)
        print(n,mp.nstr(f,10),mp.nstr((a/b)*3/f,12))
    print("PASS: exact duty volumes; diagnostics use scalar transverse laws only.")
if __name__=="__main__":
    main()
