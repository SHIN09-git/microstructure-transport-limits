from fractions import Fraction as F
# Abstract codebook with 2^20 distinct states; a two-coordinate read with
# three allowed outcomes each yields at most 9^m leaves.
states=2**20
assert 9**6<states and 9**7>states
assert F(9**6,states)<F(3,4)
print("six nine-way noisy adaptive reads cannot classify a 2^20 codebook at 3/4 success")
