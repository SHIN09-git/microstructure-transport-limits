import sympy as S
s,tau,D,xi,r=S.symbols('s tau D xi r',nonzero=True)
P=s*s*tau*tau+s*tau+D*tau*xi**2
assert S.expand(P.subs(s,(-S.Rational(1,2)+S.I*r)/tau)-D*tau*xi**2+S.Rational(1,4)+r*r)==0
print("Exact nonreal branch root coordinates: PASS")
A,B,C,E,Z=S.symbols('A B C E Z',nonzero=True)
ratio=(A+B*Z)/(C+E*Z)
assert S.simplify(S.diff(ratio,Z).subs(Z,0)+(A*E-B*C)/C**2)==0
print("Exact Möbius branch coefficient with nonzero denominator: PASS")
w,t,z1,z2=S.symbols('w t z1 z2',nonzero=True)
M=lambda z:(z+w*t)/(1+z*t/w)
assert S.cancel(M(z1)-M(z2)-(1-t*t)*(z1-z2)/((1+z1*t/w)*(1+z2*t/w)))==0
print("Exact finite-layer difference factor: PASS")
