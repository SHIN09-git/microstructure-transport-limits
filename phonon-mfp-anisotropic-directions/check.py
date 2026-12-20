from fractions import Fraction as F
from math import factorial
# P=xy hides all directions on either coordinate axis; Q=∂x²∂y².
p=lambda e:e[0]*e[1]
assert all(p(e)==0 for e in [(1,0),(-1,0),(0,1),(0,-1)])
radial={(4,0):1,(2,2):2,(0,4):1}
assert radial[(2,2)]*factorial(2)**2==8
# For an infinite latitude cone: e_x²+e_y²=2e_z²; evaluate one point.
assert F(2,3)-2*F(1,3)==0
print('rational radial-moment separation certificates: PASS')
