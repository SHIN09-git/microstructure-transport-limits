import sympy as s
t=s.symbols('t', real=True)
w=s.Function('w')(t)
m=s.symbols('m')
u=w/s.cosh(t)
a=s.simplify(s.expand_trig((s.diff(u,t,2)+2*s.tanh(t)*s.diff(u,t)+m**2*u)*s.cosh(t)))
assert s.simplify(a-s.diff(w,t,2)-(m*m-1)*w)==0
p,q,r=s.symbols('p q r')
assert s.Matrix([[q,-p],[r,-q]]).det()==p*r-q*q
print('meridional Fourier normal form and Codazzi mobility determinant: PASS')
