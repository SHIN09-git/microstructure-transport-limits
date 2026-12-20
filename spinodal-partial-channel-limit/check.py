import sympy as s
d,z,b=s.symbols('d z b',real=True)
I=s.eye(3); e=I[:,0]
A=s.Matrix([[3,1,0],[1,3,0],[0,0,3]])
B=s.Matrix([[4,0,1],[0,4,0],[1,0,4]])
G=s.Matrix([[1,d,0],[d,1,0],[0,0,1]])
Ap=A-s.diag(0,0,d)
Bp=B+s.Matrix([[0,0,0],[0,0,d],[0,0,0]])
v=s.Matrix([0,-z,1])
assert Ap*G==(Ap*G).T and Bp*G==(Bp*G).T
assert s.simplify((A+z*B)*v-(3+4*z)*v)==s.zeros(3,1)
assert s.simplify(Ap+z*Bp-A-z*B+d*v*I[:,2].T)==s.zeros(3)
F=s.Matrix([[4,1,0,0],[1,3,0,0],[0,0,3,1],[0,0,1,7]])
H=s.Matrix([[5,0,1,0],[0,4,0,-1],[1,0,4,0],[0,-1,0,b]])
a=s.eye(4)[:,0]; u=s.Matrix([0,1,z,0])
assert (F+z*H)*a==(4+5*z)*a+u
assert s.simplify((F+z*H)*u-(1+z*z)*a-(3+4*z)*u)==s.zeros(4,1)
print("exact positive-mobility pencil equivalence and fixed-mobility hidden diagonal: PASS")
