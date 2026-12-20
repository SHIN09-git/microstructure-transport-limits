from fractions import Fraction as F
q=(F(1),F(66190,705551),-F(1919,14399));Q=sum(q)
g=(F(1),-F(1,100),-F(1));z1=F(1,10);z2=F(1,50);k=F(40,183)
a1=[q[i]/(g[i]+z1) for i in range(3)];a2=[q[i]/(g[i]+z2) for i in range(3)]
assert min(a1+a2)>0 and sum(a1)*z1==sum(a2)*z2==k*Q
assert a2[1]/a1[1]==9
def C(t):
 c=[(1-t+t/100)/2,t,(1-t-t/100)/2]
 assert sum(c)==1 and min(c)>0 and sum(x*y for x,y in zip(c,g))==0
 y=sum(c[i]**2*(g[i]+z1)*(g[i]+z2)/q[i] for i in range(3))-z1*z2/Q
 assert y==-F(8823647547,6288050000)*t*t+F(2647359,950000)*t-F(805412179,585295000)
 return y
assert C(F(920,1000))<0<C(F(921,1000))
for t in (F(1,3),F(1,2),F(9,10)): assert C(t)<0
print("exact positive Manning pair; volume-frame equality at algebraic u in (0.920, 0.921)")
print("PASS")
