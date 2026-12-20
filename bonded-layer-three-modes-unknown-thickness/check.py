from fractions import Fraction as F
x=F(3,8)**16
assert 259*x<F(1,20000) and 341*x<F(1,10000)
assert 16*x<F(1,300000) and 2*48**2*x**3<F(1,300000)
assert (16**2+50)*x+x*x<1
assert F(17**2+49,16**2)*(1+14*x/16**2)<2
rtheta=F(7,169)+F(2,20000)+F(8,299999)
rl=-1+F(132,4096)+F(3,10000)+F(16,299999)
al=1+F(132,4096)+F(1,10000)+F(16,299999)
atheta=-F(1,7)+F(7,169)+F(1,20000)+F(8,299999)
assert rtheta<F(43,1000) and rl<-F(96,100)
assert al<F(104,100) and atheta<-F(1,10)
margin=F(1,10)-F(104,100)*F(43,1000)/F(96,100)
assert margin>F(1,20)
print("global inverse bound coefficient for theta greater than 1/20")
print("three-mode certified range 2*k*d >= 16, 1 <= theta <= 7")
print("PASS")
