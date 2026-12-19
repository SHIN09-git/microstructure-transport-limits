from fractions import Fraction as F

# If D is small and tau=D**a, these comparisons give the stated single power.
a=F(1,6); gap=F(2,3)*a
section_drop=a
ims=1-4*a
slice_exception=1-2*a
flux_motion=F(1,2)-2*a
cutoff_cost=F(1,2)-a
assert section_drop>gap and ims>gap
assert min(slice_exception,flux_motion,cutoff_cost)>=a
assert 2*a==F(1,3)
print("concentration: surplus / gap exponents",section_drop,ims,gap)
print("volume deficit: exceptions / transport / cutoff exponents",slice_exception,flux_motion,cutoff_cost)
print("transverse normalized rate exponent",2*a)
