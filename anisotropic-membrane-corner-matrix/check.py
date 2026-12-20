import sympy as S
z,k,A,C,mu,L=S.symbols('z k A C mu L',positive=True)
B=(L+mu)*(A-C)/(L+3*mu)
X=(C+B*k*z)*S.exp(-k*z); Z=(A+B*k*z)*S.exp(-k*z)
assert S.simplify(-mu*S.diff(X,z,2)+(2*mu+L)*k*k*X+(mu+L)*k*S.diff(Z,z))==0
assert S.simplify(-(2*mu+L)*S.diff(Z,z,2)+mu*k*k*Z-(mu+L)*k*S.diff(X,z))==0
P=mu*(S.diff(X,z)-k*Z); Q=(2*mu+L)*S.diff(Z,z)+L*k*X
W=-((X*P+Z*Q)/2).subs(z,0)
assert S.simplify(W+W.subs(C,-C)-k*(A*A+C*C)*2*mu*(L+2*mu)/(L+3*mu))==0
print("Exact isotropic Lamé response matrix: PASS")
p,r,a,beta,t,d=S.symbols('p r a beta t d',positive=True)
m=S.symbols('m',real=True)
form=p*a*a+2*m*a*t+r*t*t
assert S.simplify(form.subs(t,-m*a/r)-(p*r-m*m)*a*a/r)==0
corner=(b:=S.symbols('b',positive=True))
J=b*d*d/2+beta*(1-d)**2
d0=S.solve(S.diff(J,d),d)[0]
assert S.simplify(J.subs(d,d0)-beta/(1+2*beta/b))==0
print("Exact angular Schur complement and crossover optimization: PASS")
