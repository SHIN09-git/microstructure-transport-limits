from fractions import Fraction as F
b=F(1,3)
for L in [8,16,32,100,1000]:
 d=F(1,L);a=F(1,4)+d/2
 assert a+b-a*b-b*d==F(1,2)
 assert a<F(3,4)-d/2<F(3,4)+d/2<1
 coeff=1+2*(L-1)*(F(1,4)+F(1,4))
 assert coeff==L
 assert a*b*L/(1+(L-1)*d)>F(L,24)
print('exact equal-texture cross/tunnel volumes and continuum stiffness inequalities: PASS')
