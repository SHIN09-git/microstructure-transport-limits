import sympy as s
t=s.symbols("t")
A=s.Matrix([[0,-3,1],[-3,6,0],[1,0,-2]])
B=s.Matrix([[0,-3,0],[-3,6,2],[0,2,-4]])
vs=[(1,0,0),(1,1,0),(1,1,1),(1,2,3)]
for V in vs:
    v=s.Matrix(V)
    assert (v.T*A*v)[0]==(v.T*B*v)[0]==0
p=s.expand((A+4*t*s.eye(3)).det())
q=s.expand((B+2*t*s.eye(3)).det())
assert p==4*(16*t**3+16*t**2-22*t+3)
assert q==2*(4*t**3+4*t**2-37*t+18)
assert s.gcd(s.Poly(p,t),s.Poly(q,t)).degree()==0
for i in (-1,1):
    for j in (-1,1):
        a=-1-i*s.sqrt(2)+3*j*s.sqrt(3)
        assert s.simplify(a**2-14).is_nonzero
print('four-axial stress pencil and rank-one exclusion: PASS')
