import sympy as s
T=s.symbols('T',positive=True)
L=s.diag(-1,-2)
Q=2*s.eye(2)
S=s.Matrix([[2,s.Rational(1,2)],[s.Rational(1,2),1]])
assert L*Q==Q*L.T and L*S!=S*L.T
G=s.Matrix([[2,1],[1,1]])
Ly=G*L*G.inv(); Qy=G*Q*G.T
assert Ly*Qy==Qy*Ly.T
Qtest=s.Matrix([[3,1],[1,5]])
rates=[-1,-2]
R=s.Matrix(2,2,lambda i,j:Qtest[i,j]*(s.exp((rates[i]+rates[j])*T)-1)/(rates[i]+rates[j]))
Rr=s.Matrix(2,2,lambda i,j:s.simplify(R[i,j]*(rates[i]+rates[j])/(s.exp((rates[i]+rates[j])*T)-1)))
assert Rr==Qtest
print("exact process-noise inversion and optical-invariant reciprocity test: PASS")
