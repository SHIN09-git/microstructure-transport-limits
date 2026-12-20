import sympy as s
x,y,z,q,t,h=s.symbols('x y z q t h')
n=s.Matrix([x,y,z]);P=s.eye(3)-n*n.T
S=s.Matrix([[0,s.Rational(1,2),0],[s.Rational(1,2),0,0],[0,0,0]])
E=-P*S*P-q*x*y*n*n.T
assert s.expand(E[0,0]+E[1,1]-x*y*(2-(1+q)*(x*x+y*y)))==0
d=s.expand(E[0,1]+z*z/2+(1+q)*x*x*y*y)
assert s.rem(d,x*x+y*y+z*z-1,z)==0
v=s.Matrix([1,1,1])
for a,b in [(x,y),(y,x)]:
    g={a:1,b:t,z:h}
    J=s.Matrix([E[0,0]+E[1,1],(v.T*E*v)[0]]).subs(g).jacobian([t,h]).subs({t:0,h:0})
    assert s.simplify(J.det()-(1-q))==0
print('single-slip Fourier identities and two independent local sensitivities: PASS')
