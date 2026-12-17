from fractions import Fraction as F
import math

def zeta(t):
    return 4*t**3 if t<=F(1,2) else 1-4*(1-t)**3
def deriv(t):
    return 12*min(t,1-t)**2

eta, f=F(1,1000),F(1,7)
a=[F(1),eta]; w=[f,1-f]
ubar=sum(ai*wi for ai,wi in zip(a,w))
H=1/sum(wi/ai for ai,wi in zip(a,w))
assert H>=eta and ubar<=1
p0=sum(wi*ai for ai,wi in zip(a,w))
p1=sum(wi*H*H/ai for ai,wi in zip(a,w))
d0=sum(wi*ai/ubar**2 for ai,wi in zip(a,w))
d1=sum(wi/ai for ai,wi in zip(a,w))
assert (p0,p1,d0,d1)==(ubar,H,1/ubar,1/H)
print("exact averaged primal and dual coefficients:",p0,p1,d0,d1)
rho=F(1,24)
last=1/deriv(rho)
fv=[1/deriv(F(i,2400)) for i in range(100,2301)]
assert sum(abs(x-y) for x,y in zip(fv,fv[1:]))==2*(last-F(1,3))
print("exact inverse taper derivative sup / variation:",last,2*(last-F(1,3)))
for T in (6,12,24,48,96,192):
    e=math.exp(-T); C4=8 # illustrative value only, not assumed by theorem
    beta=e/(2*(1+math.log(C4)))
    gamma=beta/(3+beta)
    log_error=5*T-gamma*T*T/e
    rho_exp=1/(3+beta)
    assert abs(beta*rho_exp-(1-3*rho_exp))<1e-12
    print(f"T={T}: illustrative log error envelope excluding C {log_error:.8f}")
