import sympy as S
x,k,a,b,d,t,v,D,beta,l=S.symbols('x k a b d t v D beta l',positive=True,real=True)
A=(-a-3*b/k)*S.sinh(k*x)-b*x*S.cosh(k*x)
B=a*S.cosh(k*x)+b*x*S.sinh(k*x)
assert S.simplify(-S.diff(A,x,2)+2*k*k*A+k*S.diff(B,x))==0
assert S.simplify(-2*S.diff(B,x,2)+k*k*B-k*S.diff(A,x))==0
a1=-b*(3/k+d*S.coth(k*d))
assert S.simplify(A.subs(x,d).subs(a,a1))==0
assert S.simplify(S.diff(B,x).subs(x,d).subs(a,a1)+2*b*S.sinh(k*d))==0
b1=-v/(3*S.cosh(k*d)/k+d/S.sinh(k*d))
assert S.simplify(B.subs(x,d).subs(a,a1).subs(b,b1)-v)==0
Ds=4*k*S.sinh(k*d)**2/(3*S.sinh(k*d)*S.cosh(k*d)+k*d)
assert S.simplify(-4*v*b1*S.sinh(k*d)-Ds*v**2)==0
print("Exact half-strip Euler system, endpoints, and flux stiffness: PASS")
W=4*D*l**2/k**4+2*beta*(1-l)**2
ls=S.solve(S.diff(W,l),l)[0]
assert S.simplify(W.subs(l,ls)-2*beta/(1+beta*k**4/(2*D)))==0
print("Scalar membrane crossover identity: PASS")
