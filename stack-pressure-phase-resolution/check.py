from fractions import Fraction as F
for s in map(F,(1,2,3)):
    slew=s/(s+F(3,2)); amplitude=s/(s+F(1,2))
    assert 0<slew<amplitude<1
    print('s',s,'slew',slew,'amplitude only',amplitude)
# a=+1 then -1 at phase 1/2, periodic primitive rises 0 to 1/2 and falls to 0.
median=F(1,4); objective=4*median*median/2
assert objective==F(1,8)
print('piecewise-constant a: median antiderivative value 1/4, exact first-order optimum 1/8')
