import sympy as s
g,r,u,v=s.symbols("g r u v",real=True)
H=s.diag(-1,2)
K=s.Matrix([[3,g],[g,4]])
S=s.diag(r,1)
K2=(S*K+K*S)/2
A2=S.inv()*K2
assert s.simplify(S.inv()*S*H-H)==s.zeros(2)
assert s.simplify(A2[0,1]-g)==g*(1-r)/(2*r)
assert s.simplify(A2[1,0]-g)==g*(r-1)/2
T=s.Matrix([[u,v],[v,-u]])
assert (T*H-H*T)[0,1]==3*v
assert s.simplify(s.diff((T*A2-A2.T*T)[0,1],u)-(A2[0,1]+A2[1,0]))==0
for a in (1,2,3):
    assert s.Rational(3,2)/(a+s.Rational(3,2))==s.Rational(3,2*a+3)
print("exact symmetry-crossing constitutive perturbation and normalized gap coefficient: PASS")
