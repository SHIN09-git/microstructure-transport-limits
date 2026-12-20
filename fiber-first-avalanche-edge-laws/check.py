from itertools import product
from math import exp, expm1, log1p, sqrt, gamma
for q in range(1,8):
    count=sum(all(p<=i for i,p in enumerate(sorted(a),1)) for a in product(range(1,q+1),repeat=q))
    assert count==(q+1)**(q-1)
print("parking-function exact counts: q=1..7 PASS")

def quad(function, upper=32, num=65536):
    h=upper/num
    return h*sum(function((i+.5)*h) for i in range(num))
p,d=1.5,.7
C=d*p*gamma(2-1/p)
outs=[]
for N in [1000,10000,1000000]:
    def integrand(s):
        u=-expm1(-s/N)
        y=u**(1/p)
        x=min(1., y+d/N)**p
        delta=(x-u)/(1-u)
        return exp(-s)*(1. if delta>=1 else -expm1((N-1)*log1p(-delta)))
    scaled=quad(integrand)*N**(1-1/p)
    outs.append(scaled)
assert abs(outs[-1]/C-1)<.02
print("fixed-edge scaled P(B>=2):",*(f"{x:.5f}" for x in outs),"limit",f"{C:.5f}")

g,a=1.,1.5
def L(t,H):
    if H==0:
        return g*t
    if t>=H:
        return g*(t-H/3)
    return 2*g*t**1.5/(3*sqrt(H))
def IL(s,H):
    if H==0:
        return s/g
    if s>=2*g*H/3:
        return s/g+H/3
    return (1.5*s*sqrt(H)/g)**(2/3)
def cont(H):
    return quad(lambda s:exp(-s)*(-expm1(-(L(IL(s,H)+a,H)-s))))
Hs=[0.,1.,10.,100.,1e4,1e6]
vals=[cont(H) for H in Hs]
assert all(x>y for x,y in zip(vals,vals[1:]))
assert abs(vals[0]-(1-exp(-g*a)))<1e-7
C=a*g**(2/3)*(1.5)**(1/3)*gamma(4/3)
assert abs(vals[-1]*Hs[-1]**(1/3)/C-1)<.02
for H,V in zip(Hs,vals):
    print(f"crossover H={H:g}: P(B>=2)={V:.6f}")
print("large-H scaled coefficient:",f"{vals[-1]*Hs[-1]**(1/3):.6f}","limit",f"{C:.6f}")
