from fractions import Fraction as F
def T(n,u):
  a,b=F(1),u
  for _ in range(n):a,b=b,2*u*b-a
  return a
for n in range(2,26):
 for j in range(-12,21):
    u=F(j,12)
    if u==1:continue
    v=((1-T(n,u))/(n*n*(1-u)))**2
    if u<1:assert 0<=v<=min(F(1),4/(n**4*(1-u)**2))
    else:assert v>=1
print('exact convex endpoint Chebyshev probe inequalities on rational checks: PASS')
