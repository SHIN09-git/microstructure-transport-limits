import sympy as s
x,y,z=s.symbols("x y z")
q=s.Matrix([x,y,z])
E=[s.Matrix([[0,1,0],[1,-2,0],[0,0,0]]),
   s.Matrix([[0,0,1],[0,0,0],[1,0,-2]]),
   s.Matrix([[0,0,0],[0,0,1],[0,1,-2]])]
for a in E:
    assert s.trace(a)==-2
    for v in [s.Matrix([1,0,0]),s.Matrix([1,1,0]),s.Matrix([1,1,1])]:
        assert (v.T*a*v)[0]==0
f=s.expand(s.Matrix.hstack(*[(a-s.eye(3))*q for a in E]).det())
assert f==-x**3+3*x**2*y+x**2*z-x*y**2-2*x*y*z+x*z**2-y**3+3*y**2*z-5*y*z**2-z**3
for fixed in (x,y,z):
    other=[v for v in (x,y,z) if v!=fixed]
    assert list(s.groebner([f.diff(v).subs(fixed,1) for v in (x,y,z)],*other,domain=s.QQ))==[1]
Q=s.Matrix([[0,-z,y],[z,0,-x],[-y,x,0]])
P=s.Matrix([[0,0,0],[0,0,1],[0,1,0]])
assert (Q*P*Q.T).diagonal()==s.Matrix([[-2*y*z,0,0]])
print('orthogonal quadratic blindness and three exact nonsingular oblique charts: PASS')
