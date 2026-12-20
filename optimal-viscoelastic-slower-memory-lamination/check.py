from fractions import Fraction as F
a,b,f=F(1),F(3),F(4,5); q=(1-f)/f
A,B,D=b*(b+1),2*a*b+a+b,a*(a+1)
G=lambda x:(b-a)**2*(x+x*x)/(A+B*x+D*x*x)
assert (A,B,D)==(12,10,2)
assert (1+q)**2<1+(A-B)/D
single=f*G(q)
test=F(2,5)
two=f*q/test*G(test)
assert (single,two)==(F(8,117),F(7,102)) and two>single
print("fixed fractions: rank-two witness 7/102 beats series laminate 8/117")
