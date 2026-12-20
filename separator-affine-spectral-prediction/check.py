
from fractions import Fraction as F

H=F(0); A=F(1,2); Q=F(1,8); t=F(16,25)
p=(A-H)/Q-1
same=H+(A-H)*t/(t+p)
bound=H+t*Q/(1-(1-t)*Q/(A-H))
assert same==bound and bound>H+t*Q
print("single tilted chamber realizes budget lower bound:",bound,"vs chord",H+t*Q)

mass=[F(2,7),F(3,7),F(1,14)]
y=[F(1,9),F(1,3),F(11,13)]
Q=sum(v*u for v,u in zip(mass,y))
prob=[v*u/Q for v,u in zip(mass,y)]
t0=F(16,25)
X=[t0/(1-(1-t0)*u) for u in y]
x0=sum(p*x for p,x in zip(prob,X))
print("normalized second reading:",f"{float(x0):.8f}")
for t in [F(9,25),t0,F(81,100),F(1)]:
    psi=lambda x:t*(1-t0)*x/((t-t0)*x+t0*(1-t))
    direct=sum(v*u*t/(1-(1-t)*u) for v,u in zip(mass,y))/Q
    assert direct==sum(p*psi(x) for p,x in zip(prob,X))
    a=psi(x0);b=t+(1-t)*(x0-t0)/(1-t0)
    lo,hi=(a,b) if t<t0 else (b,a)
    assert lo<=direct<=hi
    print(f"t={float(t):.2f}: [{float(lo):.8f}, {float(hi):.8f}], exact model {float(direct):.8f}")
print("all transforms and inequalities: exact rational PASS")
