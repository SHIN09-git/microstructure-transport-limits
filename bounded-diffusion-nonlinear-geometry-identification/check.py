from fractions import Fraction as F
from itertools import product
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def solve(p,j,R):
 q=[F(0)]*(len(p)+1)
 for k,t in enumerate(p):
  q[k+1]=t*R*R/F((2*k+2)*(2*k+j))
 q[0]=-sum(q[1:]);return q
def integ(p,j,R):return R*sum(x/F(2*k+j) for k,x in enumerate(p))
def data(j,R):
 u=[[F(1)]]
 for _ in range(3):u.append(solve(u[-1],j,R))
 linear=[integ(v,j,R) for v in u]
 triple=[]
 for k in range(4):
  val=F(0)
  for i,l,m in product(range(k+1),repeat=3):
   if i+l+m==k:val+=2**i*integ(mul(u[i],mul(u[l],u[m])),j,R)
  triple.append(val)
 q2=[2**i*linear[i]-triple[i] for i in range(4)]
 return linear,q2,integ(mul(u[1],mul(u[1],u[1])),j,R)
S,L,B=data(3,1),data(1,1),data(3,2)
assert all(S[0][i]+L[0][i]==2*B[0][i] for i in range(4))
assert S[2]==F(-2,8505) and L[2]==F(-2,35)
delta=[S[1][i]+L[1][i]-2*B[1][i] for i in range(4)]
assert delta==[0,0,0,F(-16,2835)]
print('linear coefficients matched through s^4 on the analytic identity')
print('second-harmonic mixed-minus-large coefficients s to s^4:',*delta)
print('PASS')
