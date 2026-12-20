from fractions import Fraction as F
n=8
eta=F(1,2000); a=F(1,10); base_slope=F(1,8)
assert F(16*n*(n-2),4**(n-2))<1
assert F(9*7,4*8*6)<1
for n in range(8,100):
    assert 8+4*n+F((n+2)**2+n*n,n)<=8*n
    assert F(9,8)*8*n*n+2*((n-2)**2+F(9,8)*(n+2)**2)<15*n*n
    assert (n+1)*F(17,4)+F(17,4)<6*n
assert a-8*eta/8>0
assert 2*base_slope*a-15*eta>0
assert (2*base_slope*a+15*eta)/(2*(a-eta))<F(1,4)
assert F(1,4)-2*base_slope*a-6*eta/8>0
lm,l0,lp=F(8),F(19,2),F(11)
c=(l0-lm)/(lp-l0)
assert 1-(1+c)+c==0 and lm-(1+c)*l0+c*lp==0
print("uniform lower-family law slope magnitude below 1/4")
print("two exact endpoint cancellation equations verified")
print("PASS")
