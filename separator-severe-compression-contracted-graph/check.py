
from fractions import Fraction as F
for t in map(F,[".01",".1","1","5"]):
    gamma=F(3); M=F(5)
    u=t*F(10)/(gamma+t*M) # horizontal drop 2 sqrt(M) - sqrt(M) u
    val=gamma*u*u+t*M*(2-u)**2
    assert val==t*4*M*gamma/(gamma+t*M)
print("one-dimensional attaining model: exact all-t lower bracket")
C=F(35,3)
for t in map(F,[".01",".1","1","5"]):
    # E_v=(u-1)^2. E_h=(u-v-2)^2+2(v-3)^2+u^2.
    # Contract vertical optimum u=1, then eliminate v=(u+4)/3.
    u=(1+F(10,3)*t)/(1+F(5,3)*t)
    v=(u+4)/3
    value=(u-1)**2+t*((u-v-2)**2+2*(v-3)**2+u*u)
    assert t*C/(1+4*t)<=value<=t*C
    print(f"t={float(t):.2f}: exact graph {float(value):.8f}; contracted {float(t*C):.8f}")
print("vertical contraction and horizontal matrix bound: PASS")
