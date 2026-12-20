import sympy as s
p=s.symbols("p")
A=s.diag(3,2);B=s.Matrix([[4,1],[1,3]]);D=s.diag(s.Rational(1,4),-s.Rational(1,4))
X=-p*(B+D)-p*p*A
Y=-p*(B-D)-p*p*A
I=s.eye(2)
def lower(M):return M.applyfunc(lambda x:s.expand(x).series(p,0,3).removeO())
F=lower((I+Y+Y*Y/2)*(I+X+X*X/2))
R=lower((I+X+X*X/2)*(I+Y+Y*Y/2))
def lg(F):
    P=F-I
    return lower(P-P*P/2)
LF,LR=lg(F),lg(R)
assert s.simplify((LF+LR)/2+2*p*B+2*p*p*A)==s.zeros(2)
assert s.simplify((LF+LF.T)/2+2*p*B+2*p*p*A)==s.zeros(2)
assert LF!=LR
print("exact long-wave matrix coefficient, reversed schedule and adjoint projection: PASS")
