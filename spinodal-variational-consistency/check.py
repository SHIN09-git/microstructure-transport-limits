import sympy as s
z=s.symbols("z",nonzero=True)
u=(z+1/z+z**4+z**-4)/2
def d(f,n=1):
    for _ in range(n):
        f=s.expand(s.I*z*s.diff(f,z))
    return f
terms=[d(u*u*d(u))/2,-d(u*u*d(u,3))/2,-d(u*d(u)*d(u,2)),-d(d(u)**3)]
M=s.Matrix([[2*s.expand(v).coeff(z,k) for v in terms] for k in (3,12,6,9)])
R=s.Rational
assert M==s.Matrix([[R(-3,8),R(-3,8),R(-3,4),R(-3,4)],[-6,-96,-192,-192],
                    [R(-9,2),R(-99,2),R(-63,2),-18],[R(-81,8),R(-1161,8),-189,-108]])
assert M.det()==R(4428675,32)
a,c,B=s.symbols("a c B")
kappa=1-2*a*c
mob=1/kappa
lam=a
assert s.simplify(mob*kappa)==1
assert s.simplify(mob*(s.diff(kappa,c)+2*lam))==0
assert s.diff(lam,c)==0 and s.diff(kappa,c)/2!=lam
print("exact cubic probe determinant and full nonvariational constitutive alias: PASS")
