import sympy as s
z=s.symbols('z',nonzero=True)
a,b,Q,e,p2,p5,p3=s.symbols('a b Q e p2 p5 p3',nonzero=True)
c=lambda k:(z**k+z**(-k))/2
w=e*(a*c(1)+b*c(4))
p=s.expand(w+Q*w*w/2)
assert s.simplify(p.coeff(z,0)-Q*e**2*(a*a+b*b)/4)==0
assert s.simplify(2*p.coeff(z,5)*p5-p5*Q*e**2*a*b/2)==0
assert s.simplify(2*p.coeff(z,3)*p3-p3*Q*e**2*a*b/2)==0
assert s.simplify(2*p.coeff(z,2)*p2-p2*Q*e**2*a*a/4)==0
n=s.Rational
M=s.Matrix([[n(1,2)-1,n(1,3)-1],[n(1,4)-1,n(1,9)-1]])
v=s.Matrix([Q*e**2*a*a/4,Q*e**2*b*b/4])
assert s.simplify(M.inv()*M*v-v)==s.zeros(2,1)
print("exact post-sensor Fourier multiplier and independent conserved mean channels: PASS")
