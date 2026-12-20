import sympy as s
r=s.symbols("r")
A=s.diag(3,2); B=s.Matrix([[4,1],[1,3]]); D=s.diag(s.Rational(1,4),-s.Rational(1,4))
L1=-r*(B+D+r*A); L2=-r*(B-D+r*A)
assert s.simplify(L2*L1-L1*L2-2*r*r*(B*D-D*B))==s.zeros(2)
assert B*D!=D*B and s.trace(B*D-D*B)==0
u,v,w=s.symbols('u v w')
S=s.Matrix([[u,v],[v,w]])
equations=[(S*A-A*S)[0,1],(S*B-B*S)[0,1],s.trace(S)-2]
assert s.Matrix(equations).jacobian([u,v,w]).det()!=0
G=s.Matrix([[2,1],[0,1]])
V=s.Matrix([[2,0],[0,3]])
P=s.Matrix([[1,1],[0,1]])
Q=s.Matrix([[2,0],[1,1]])
assert s.simplify((G*Q*P*V*G.T)*(G*P*V*G.T).inv()-G*Q*G.inv())==s.zeros(2)
assert (G*Q*G.inv()).det()==Q.det()
print("matrix anchor cancellation, determinant and noncommuting effective-coefficient shift: PASS")
