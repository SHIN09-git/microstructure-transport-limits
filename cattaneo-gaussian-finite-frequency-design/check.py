import sympy as S
x,a,b,t=S.symbols('x a b t',positive=True)
series=S.series((1+x)*(1+x+a*x*x)**(-S.Rational(1,2)),x,0,4).removeO().expand()
expect=series.subs(a,1/b)
m0=expect.coeff(x,1); m1=-expect.coeff(x,2); m2=expect.coeff(x,3)
assert m0==S.Rational(1,2)
assert m1==S.Rational(1,8)+1/(2*b)
assert m2==S.Rational(1,16)+1/(4*b)
assert S.cancel(m0*m2-m1*m1-(1-16/b**2)/64)==0
print("Exact Gaussian high-frequency moment cutoff b=4: PASS")
w1,w2,u1,u2,v1,v2=S.symbols('w1 w2 u1 u2 v1 v2')
phi=(u1*t+v1*w1)/(t*t+w1*w1)+(u2*t+v2*w2)/(t*t+w2*w2)
P=(u1*t+v1*w1)*(t*t+w2*w2)+(u2*t+v2*w2)*(t*t+w1*w1)
assert S.cancel(phi*(t*t+w1*w1)*(t*t+w2*w2)-P)==0
print("Exact positive-relaxation cone denominator clearing: PASS")
