from fractions import Fraction as Q
# h geometric accuracy: O(h^-1) deterministic labels; h^(3/2) residual.
to_eps=Q(2,3)
prep=-to_eps
random=2*to_eps-2
assert prep==random==Q(-2,3)
# Lower patch length r: surface m=2, height gamma*r^2.
bit=4
sd=bit-1
piola_remainder=2+1
assert sd==piola_remainder==3
assert Q(-2,sd)==prep
print("preprocessing/random labels balance epsilon^-2/3")
print("lower random fluctuation and Piola remainder both order r^3 with distinct gamma powers")
