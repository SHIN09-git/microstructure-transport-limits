from fractions import Fraction as Q
u,v=Q(1,4),Q(1,3)
w1,w2=Q(2),Q(3)
R=u+v
bare=(w1-w2)*u*v/R
outer=(w1-w2)*u*v/(2+R)
assert (bare,outer)==(Q(-1,7),Q(-1,31))
assert R==Q(7,12)
print("gap resistance",R)
print("prototype ordering derivative difference: bare",bare,"with both slabs",outer)
