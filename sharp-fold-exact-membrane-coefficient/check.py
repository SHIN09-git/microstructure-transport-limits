import sympy as S
z,k,A,C,delta,beta,d=S.symbols('z k A C delta beta d',real=True)
B=(A-C)/3
X=(C+B*k*z)*S.exp(-k*z)
Z=(A+B*k*z)*S.exp(-k*z)
assert S.simplify(-S.diff(X,z,2)+2*k*k*X + k*S.diff(Z,z))==0
assert S.simplify(-2*S.diff(Z,z,2)+k*k*Z-k*S.diff(X,z))==0
PX=(S.diff(X,z)-k*Z)/2
PZ=S.diff(Z,z)
work=-((X*PX+Z*PZ)/2).subs(z,0)
assert S.simplify(work-k*(A*A+C*C+A*C)/3)==0
assert S.simplify(work+work.subs(C,-C)-2*k*(A*A+C*C)/3)==0
print("Exact decaying half-space and mixed traction work: PASS")
t=S.symbols('t', real=True, nonnegative=True)
Y=delta*S.exp(-2*t/S.pi)
c=S.integrate(S.pi/2*S.diff(Y,t)**2+2*Y**2/S.pi,(t,0,S.oo))
assert S.simplify(c-delta**2)==0
print("Exact local scalar fold cost: 1 times jump squared")
w=d*d/3+beta*(1-d)**2
dj=S.solve(S.diff(w,d),d)[0]
assert S.simplify(w.subs(d,dj)-beta/(1+3*beta))==0
print("Exact normalized two-sheet transition: 2 beta/(1+3 beta)")
