from fractions import Fraction as F
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def solve(p,j,R):
 q=[F(0)]*(len(p)+1)
 for k,t in enumerate(p):q[k+1]=t*R*R/F((2*k+2)*(2*k+j))
 q[0]=-sum(q[1:]);return q
def integ(p,j,R):return R*sum(x/F(2*k+j) for k,x in enumerate(p))
def dat(j,R,m):
 u=[[F(1)]]
 for _ in range(3):u.append(solve(u[-1],j,R))
 v=[[F(1)],[F(0)],[F(0)],[F(0)]]
 for _ in range(m):
  out=[[F(0)] for k in range(4)]
  for i in range(4):
   for k in range(4-i):
    q=mul(v[i],u[k]);dest=out[i+k]
    if len(dest)<len(q):dest.extend([F(0)]*(len(q)-len(dest)))
    for z,p in enumerate(q):dest[z]+=p
  v=out
 ans=[]
 for k in range(4):
  Qj=m**k*integ(u[k],j,R)
  Cj=sum(m**i*integ(mul(u[i],v[k-i]),j,R) for i in range(k+1))
  ans.append(Qj-Cj)
 return ans
for m in range(2,8):
 sl,sp,big=dat(1,1,m),dat(3,1,m),dat(3,2,m)
 d=[a+b-2*c for a,b,c in zip(sl,sp,big)]
 K=F(m*(m-1)*(2*m-1),3)
 assert d==[0,0,0,-8*K/2835]
 print('harmonic order',m,'matched lower coefficients; s^4 gap',d[-1])
print('PASS')
