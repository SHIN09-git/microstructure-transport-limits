from fractions import Fraction as F
f=lambda y,g:y/(1+g*y)
for w,b,g in [(F(3),F(1),F(1,10)),(F(8),F(15,2),F(2)),(F(4,5),F(1,7),F(1,2))]:
 m=(w+b)/2
 delta=2*f(m,g)-f(w,g)-f(b,g)
 rhs=g*(w-b)**2/(2*(1+g*w)*(1+g*b)*(1+g*m))
 assert delta==rhs>0
 print('positive finite local split',delta)
for q,j in [(F(1,9),F(3)),(F(2,7),F(1,3)),(F(7,8),F(17,5))]:
 # Scale c*x=1, hence gamma=j.
 r=(j-1)/(j+1)
 assert f((1-q)/(1+q),j)==(1-(1-r)*q/(1-r*q))/(1+j)
assert sum(F(1,4)**k for k in range(1,6))<F(1,2)
print('slab inverse kernel form and weighted tail contraction checked')
print('PASS')
