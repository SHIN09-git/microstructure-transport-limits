import sympy as s
x,y,z,h=s.symbols('x y z h',nonzero=True)
a,c,d=s.symbols('a c d')
S=s.Matrix([[a,c],[c,d]])
b=s.Function('B')(z/h)
f=s.Function('f')(x,y)
# B'(z/h) in shape notation below; d/dz adds 1/h.
Bprime=h*s.diff(b,z)
Bpp=h*s.diff(Bprime,z)
T=S*f*Bpp/h
j=-S*s.Matrix([s.diff(f,x),s.diff(f,y)])*Bprime
k=h*b*(a*s.diff(f,x,2)+2*c*s.diff(f,x,y)+d*s.diff(f,y,2))
M=T.row_join(j).col_join(j.T.row_join(s.Matrix([[k]])))
for i in range(3):
    assert s.simplify(sum(s.diff(M[i,l],v) for l,v in enumerate([x,y,z])))==0
mu,lam=s.symbols('mu lam',positive=True)
u=2*lam/(2*mu+3*lam)
assert s.simplify(2*(1-u)*lam/u-(2*mu+lam))==0
print("exact invisible-layer equilibrium and four-axis normal-traction formula: PASS")
