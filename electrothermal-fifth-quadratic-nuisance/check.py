from fractions import Fraction as F
mul=lambda u,v:(u[0]*v[0]-u[1]*v[1],u[0]*v[1]+u[1]*v[0])
add=lambda u,v:(u[0]+v[0],u[1]+v[1])
scale=lambda q,u:(q*u[0],q*u[1])
conj=lambda u:(u[0],-u[1])
for a in map(F,('11/5','3','9','21')):
 for t in map(F,('1/100','1','5','100')):
  x=(a,t);y=(a,2*t)
  N=mul(add(x,y),add(mul(x,x),(-3,0)))
  D=scale(2,mul(y,add(mul(y,y),(-3,0))))
  z=mul(N,conj(D))
  target=-2*a*t*((5*a*a-3)*(a*a-3)+(23*a*a-21)*t*t+28*t**4)
  assert z[1]==target<0
  if a==3 and t==1: print('illustrative phase ratio imaginary part',z[1]/sum(x*x for x in D))
print('all test imaginary signs strictly negative; real nuisance cannot cancel')
print('PASS')
