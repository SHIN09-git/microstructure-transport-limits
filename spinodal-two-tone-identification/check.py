import sympy as s
z=s.symbols("z",nonzero=True)
u=(z+z**(-1)+z**4+z**(-4))/2
def d(f,n=1):
    for _ in range(n):
        f=s.expand(s.I*z*s.diff(f,z))
    return f
terms=[d(u*u,2)/2,-d(u*d(u,3)),-d(d(u)**2,2)]
M=s.Matrix([[2*s.expand(v).coeff(z,k) for v in terms] for k in (2,8,5)])
assert M==s.Matrix([[-1,-1,-2],[-16,-256,-512],[-s.Rational(25,2),-s.Rational(325,2),-100]])
assert M.det()!=0
B,A,G=s.symbols("B A G")
a,b,c=M*s.Matrix([B,A,G])
H=(16*a-b)/240
assert s.simplify(H-A-2*G)==0
assert s.simplify((c+(25*B+325*H)/2)/225-G)==0
print("exact self- and mixed-harmonic recovery of the square-gradient coefficient: PASS")
