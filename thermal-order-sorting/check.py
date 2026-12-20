from fractions import Fraction as Q
import sympy as s
p,q,r,j,u,v,w,x,A,B,C=s.symbols('p q r j u v w x A B C')
P=s.Matrix([[p,q],[r,j]]); H=s.Matrix([[A,B],[C,A]])
Z=s.Matrix([[u,v],[w,x]])
J=Z*s.diag(1,-1)*P; K=Z*H*P
raw=(J[0,0]-J[1,1])*K[0,1]-(K[0,0]-K[1,1])*J[0,1]
want=2*A*(u*v+q*j)+B*(u*u+j*j)+C*(v*v+q*q)
assert s.cancel((raw-want).subs({j:(1+q*r)/p,x:(1+v*w)/u}))==0
e=Q(1,10); jump=Q(3,2)
assert jump*e*e==(2*jump*e)**2/(4*jump)
print("adjacent-swap numerator identity: PASS")
print("binary moment stability equality: PASS")
