import sympy as S
t,L,d,B=S.symbols('t L d B',real=True,positive=True)
k=2/S.pi
Y=d*S.sinh(k*(L-t))/S.sinh(k*L)
assert S.simplify(S.diff(Y,t,2)-k*k*Y)==0 and S.simplify(Y.subs(t,0)-d)==0 and Y.subs(t,L)==0
cost=-S.pi/2*d*S.diff(Y,t).subs(t,0)
assert S.simplify(cost-d**2*S.coth(k*L))==0
print("Exact finite-log-radius corner coefficient: coth(2 L/pi)")
q=S.symbols('q',positive=True)
x=S.symbols('x',real=True)
f=q*x*x/3+B*(1-x)**2
p=S.solve(S.diff(f,x),x)[0]
assert S.simplify(f.subs(x,p)-B/(1+3*B/q))==0
print("Exact two-sheet transition: 2 beta/[1+3 beta tanh(2 L/pi)]")
