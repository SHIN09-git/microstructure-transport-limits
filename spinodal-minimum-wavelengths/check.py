import sympy as s
z=s.symbols("z")
ze,zb,zf=1,2,4
q=s.Rational(1,20)
A=s.diag(2,3,4)+s.Matrix([[0,-q*ze,0],[-q*ze,0,-q*zb],[0,-q*zb,0]])
B=5*s.eye(3)+s.Matrix([[0,q,0],[q,0,q],[0,q,0]])
E=s.diag(0,0,1)
L=A+z*B
Lp=L+q*(z-zf)*E
row=s.Matrix([[1,0,0]])
for z0 in (ze,zb,zf):
    for p in range(6):
        assert row*L.subs(z,z0)**p==row*Lp.subs(z,z0)**p
assert s.Matrix.vstack(row,row*L.subs(z,zf),row*L.subs(z,zf)**2).det()!=0
x=s.Matrix([1,2]); y=s.Matrix([2,-1]); u,v=s.symbols("u v")
assert s.expand((u*x*x.T+v*y*y.T).det())==25*u*v
print("exact three-wavelength alias and rank-two obstruction: PASS")
