from fractions import Fraction as F
import math
for c in [F(1,2),F(2,3),F(4,5),F(9,10)]:
    for u in [c,(1+c)/2,F(1)]:
        A=(1-u)*(1+u-c)
        B=(1-c)**2/c+(u-c)*(u+1/c)
        D=A*B-(u-c)**2*(1-u*u)
        Z=u*u+(2*c*c-4*c+2)*u-2*c**3+4*c*c-4*c+1
        assert D==(1-u)*Z/c>=0
        a=1/(2*c); b=a-F(1,2)
        assert a-b==F(1,2)==a*c*c+b*c
for n in [3,4,5,6,9,16]:
    c=math.cos(math.pi/n)
    print(n,round(2/c-1,8),round(1/c**2,8))
print("angular dual and extremizer identities pass")
