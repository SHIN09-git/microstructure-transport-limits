import sympy as s
x=s.symbols('x',real=True)
E=s.Matrix([[s.Rational(2),s.Rational(1,2)],[s.Rational(1,2),3]])
v=s.Matrix([[1,0]])
O=s.Matrix.vstack(v,v*E)
assert O.inv()*s.Matrix.vstack(v*E,v*E*E)==E
A=s.Matrix([[3,1,0],[1,2,0],[0,0,2]])
B=s.Matrix([[4,0,1],[0,1,0],[1,0,1]])
w=s.Matrix([0,-x,1])
assert s.simplify((A+x*B)*w-(2+x)*w)==s.zeros(3,1)
assert v*s.diag(1,2)**9==v*s.diag(1,3)**9==v
for t in (2,3):
    C=s.diag(1,t)
    F=s.Matrix([[20,1],[1,20]])
    L=(F-C)/3
    H=C-L
    assert L.det()>0 and H.det()!=0 and C*F-F*C!=s.zeros(2)
print("finite-time scalar rows, two-wavelength alias and moving blind direction: PASS")
