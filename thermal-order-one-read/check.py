from fractions import Fraction as Q
e=Q(1,10); T=Q(1); a=Q(1,3); J=Q(2)
# For a binary swap, F is a triangle of height J*e and base 2e.
unweighted=J*e**2
terminal_weighted=J*e**3
interior_weighted=J*e**2*(a+e)
norm=2*J*e
assert unweighted==norm**2/(4*J)
assert terminal_weighted==norm**3/(8*J**2)
assert interior_weighted>a*unweighted
# Feasible regional cumulative bounds at position x.
t=Q(2);l=Q(1);h=Q(4);m=Q(5);x=Q(3,4)
max_mass=l*x+min((h-l)*x,m-l*t)
min_mass=l*x+max(Q(0),m-l*t-(h-l)*(t-x))
assert (min_mass,max_mass)==(Q(3,4),Q(3))
print("first-moment and terminal cubic binary examples: PASS")
print("local cumulative mass envelopes: PASS")
