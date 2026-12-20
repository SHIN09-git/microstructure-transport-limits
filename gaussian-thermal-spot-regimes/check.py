from fractions import Fraction as F
assert F(1,12)+F(1,12)==F(1,6)<F(1,3)
assert 24*12<2**72
# At L v=t, cubic combines t cubed, t*eta, and t cubed/L squared terms.
t3=1-F(1,2)-1-F(3,8)
te=-2+1+F(1,2)
t3v=2-F(2,3)
assert (t3,te,t3v)==(-F(7,8),-F(1,2),F(4,3))
assert F(1,50)-F(1,9)<0
assert (F(4,100)**2)*F(1,2) < F(19,1000)/2
print("wide-spot remainder is smaller than leading negative imaginary part")
print("critical cubic t^3*(-7/8+4/(3L^2))-t*eta/2")
