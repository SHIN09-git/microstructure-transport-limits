from fractions import Fraction as F
def prod(xs):
   p=1
   for x in xs: p*=x
   return p
def tuple3(xs):
   a,b,c=xs
   return sum(xs),a*b+a*c+b*c,a*b*c
u=[F(-1),F(0),F(1)]
v=[F(-8,7),F(3,7),F(5,7)]
assert tuple3(u)==(0,-1,0) and tuple3(v)==(0,-1,F(-120,343))
for d in [F(1,16),F(1,32),F(1,64)]:
   x,y=[1+d*a for a in u],[1+d*a for a in v]
   t,w=tuple3(x),tuple3(y)
   assert t[:2]==w[:2] and abs(t[2]-w[2])==F(120,343)*d**3
   assert max(abs(a-b) for a,b in zip(x,y))==F(3,7)*d
   t=tuple3([1-d,1,1+d]); w=tuple3([1,1,1])
   assert max(abs(a-b) for a,b in zip(t,w))==d*d
print('uniform 3-root alias: coefficient gap (120/343)*delta^3, root gap (3/7)*delta')
print('pointwise exactly repeated reference: pair split produces delta^2 coefficient gap')
