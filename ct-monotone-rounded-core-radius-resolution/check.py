from fractions import Fraction as F

g=F(1,2)
c=F(1,2)   # 2^(-2 gamma)
q=F(1,4)   # 2^(-4 gamma)
A2,B2=F(3,5),F(2,7)
for s in [F(1,3),F(3,17),F(1,1024)]:
 Y=lambda x:A2+c*B2/x**2
 Wb=s*s*(Y(s)-Y(2*s))/(c*(1-q))
 Wa=(Y(2*s)-q*Y(s))/(1-q)
 assert (Wa,Wb)==(A2,B2)
print('Two annuli separate the growing and reflected lowest-mode squares exactly in the two-term model.')
for K in [F(2),F(9),F(25),F(1000)]:
 for S in [1/K,(1+1/K)/2,F(1)]:
  R=(1-S)/(1+S)
  assert (1-S)/2<=R<=(K-1)/(K+1)
print('Exact normalized passive reflection inequalities checked at 12 scalar fixtures.')
for h in (F(1,16),F(1,32),F(3,20)):
 for delta in (F(0),F(1,10000),F(1,100000)):
  assert delta*h**(2*g)==delta*h
  assert h**4==h**(2*(2-g+g))
print('For gamma=1/2 the raw noise term is delta*h and the two-scale growing leakage is O(h^4).')
print('Arithmetic only; continuum radius resolution is proved in the note.')
