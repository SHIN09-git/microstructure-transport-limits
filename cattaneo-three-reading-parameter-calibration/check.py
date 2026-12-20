import sympy as s
q,posR,k,C,tau,G,h,D,p,a=s.symbols('q R k C tau G h D p a',positive=True)
f=s.sqrt(1+q**(-2))
g=1/(s.sqrt(2)*q*s.sqrt(f+1))
assert s.simplify(q*s.diff(g,q)/g+s.Rational(1,2)+1/(2*f))==0
assert s.simplify(2*g*g-(f-1))==0
print("Exact zero-mode imaginary-root and ratio derivative identities: PASS")
z=(1+p)/s.sqrt(p*p+p+a)
assert s.simplify((1+p)**2/z**2-p*p-p-a)==0
print("Exact one-mode inverse identity: PASS")
K=s.sqrt(tau/(k*C))
assert s.simplify((h*G)*((posR/h)+(K/h)*z)-G*(posR+K*z))==0
assert s.simplify(h*k/(h*C)-k/C)==0
print("Exact unknown-gain scaling symmetry: PASS")
