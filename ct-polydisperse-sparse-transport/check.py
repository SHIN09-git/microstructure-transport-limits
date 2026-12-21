from fractions import Fraction as F
for x,y,z,w in ((F(1,10),F(-1,9),F(1,12),F(1,2)),(F(-1,7),F(1,6),F(0),F(3,4))):
 assert ((x+w)+(x-w))/2==x
 assert ((x+w)-(x-w))**2/4+y*y+z*z==w*w+y*y+z*z
def Q(r):
 x=(0,1,4)
 return sum(r[i]**3*r[j]**3*F(1,abs(x[i]-x[j])**3) for i in range(3) for j in range(3) if i!=j)
a,b=F(1),F(3,4)
rA=(a,b,b);rB=(b,b,a)
assert sorted(rA)==sorted(rB) and sum(x**3 for x in rA)==sum(x**3 for x in rB)
assert Q(rA)-Q(rB)==2*(a**3-b**3)*b**3*(1-F(1,27))>0
print('exact chord center and radius recovery identities')
print('same radius histogram and sites; distinct marked pair weight')
print('PASS')
