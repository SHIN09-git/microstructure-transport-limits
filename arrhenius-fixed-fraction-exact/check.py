from fractions import Fraction as F
a,b=F(4),F(1)
for i in range(1,10):
 p=F(i,10);H=1/((1-p)/a+p/b);A=a*(1-p)+b*p
 for j in range(11):
  K=H+(A-H)*F(j,10)
  qb=(a-K)/(a-b);qa=1-qb
  p0=(p*a*(a-b)/(a-K)-b)/(a-b)
  f0=(a-(1-p)*b*(a-b)/(K-b))/(a-b)
  assert p<=p0<=1 and 1-p<=f0<=1
  H0=a*b/(b+p0*(a-b));H1=a*b/(a-f0*(a-b))
  assert p/p0*H0+(1-p/p0)*a==K
  assert (1-p)/f0*H1+(1-(1-p)/f0)*b==K
  lo=b*qb*qb/(K*p);hi=1-a*qa*qa/(K*(1-p))
  assert lo==p*H0*H0/(b*K)<=hi==1-(1-p)*H1*H1/(a*K)
  assert b*qb*qb/(K*lo)==p and 1-a*qa*qa/(K*(1-hi))==p
a,b,K=F(26,100),F(7,1000),F(16,100);theta=F(1,3)
qb=(a-K)/(a-b);qa=1-qb
pmin=b*qb*qb/(K*theta);pmax=1-a*qa*qa/(K*(1-theta))
print("99 exact fixed-volume laminate endpoint checks")
print("illustrative inverse fraction:",float(pmin),float(pmax))
print("PASS")
