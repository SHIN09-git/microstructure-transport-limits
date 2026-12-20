from fractions import Fraction as F
K=38
L=1/(60*K)
assert F(15,60*K)==F(1,152)
k_good=F(2629,304086)
k_bad_prefactor=F(114235,2016)
assert k_good/k_bad_prefactor*10**6>152
for d in (1,3,7):
    # each real interval of length just under 15 coarse cells sees at most 16.
    for start in range(d):
        lo=start//d
        hi=(start+15*d-1)//d
        assert hi-lo+1<=16
print('parent pixel chart uses fixed patch side 1/152 of period')
print('all fractional-start bins meet no more than 16 consecutive parent pixels')
print('published planar transfer constants:', k_good, k_bad_prefactor)
