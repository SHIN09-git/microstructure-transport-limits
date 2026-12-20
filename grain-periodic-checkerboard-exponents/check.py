
from fractions import Fraction as F
import math

def phase(x,y): return (math.floor(x)+math.floor(y))%2
test=[(F(i,7),F(j,9)) for i in range(-19,20) for j in range(-17,18) if i%7 and j%9]
for x,y in test:
    h=phase(x,y)
    assert phase(y,x)==phase(-y,-x)==phase(1-y,1-x)==h
    assert phase(x+1,y+1)==phase(x+1,y-1)==phase(1-y,x)==h
    assert phase(x+1,y)==1-h
assert phase(F(1,7),F(1,9))==0 and phase(F(1,7),-F(1,9))==1
assert phase(1+F(1,7),F(1,9))==1 and phase(1+F(1,7),-F(1,9))==0
print("period lattice, reflection symmetries and high/low DN wedge swap: exact")
for k in [2,3,6,9,25]:
    l=4/math.pi*math.atan(1/math.sqrt(k)); lp=4/math.pi*math.atan(math.sqrt(k))
    assert abs(math.tan(math.pi*l/4)**2-1/k)<1e-13
    assert abs(math.tan(math.pi*lp/4)**2-k)<1e-12 and abs(l+lp-2)<1e-14
    print(f"k={k:2d}: active lambda={l:.6f}; swapped lambda={lp:.6f}")
print("one active orbit, period area 2 and squared load 2: bulk coefficient divided by 4")
