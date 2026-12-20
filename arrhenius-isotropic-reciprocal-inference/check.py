from fractions import Fraction as F
def x(z):return ((1+z)/(1-z))**2
a,b=F(1,5),F(2,5)
for z in [F(-3,10),-b,F(-3,5)]:
    v=z*z
    assert x(-z)==1/x(z)
    label="interior" if a*a<v<b*b else "endpoint" if v in (a*a,b*b) else "exterior"
    print("x",x(z),"reciprocal",x(-z),label)
# The scalar geometric-mean response has phase power 1/2.
# For sqrt(k)=x^(1/4), use z from a rational fourth root w0.
w0=F(3,2); x0=w0**4; w=w0**2
z=(w-1)/(w+1); G=(w0-1)/(w0+1)
dzdx=(1-z*z)/(4*x0)
Gdx=(1-G*G)/(8*x0)
Cv=G*Gdx/(z*dzdx)
power=(1-z*z)*z*Cv/(G*(1-G*G))
assert power==F(1,2)
print("power-diagnostic identity",power)
