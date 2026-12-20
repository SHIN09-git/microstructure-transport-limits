from fractions import Fraction as Q
for a in (Q(1,3),Q(1),Q(7,2)):
 for g in (Q(1,99),Q(1,8),Q(1,2),Q(1)):
  b=(4-g)*a
  center=(b+4*a)/2
  h=g/2
  assert a<=center-a<=b and 4*a<=center+a<=4*b
  assert center-a*h==b and center+a*h==4*a
  rho=(1+h)/(1-h)
  ext=(1+h*h)/(1-h*h)
  assert (rho+1/rho)/2==ext
  T=[Q(1),ext]
  for n in range(2,14):T.append(2*ext*T[-1]-T[-2])
  assert all(T[n]==(rho**n+rho**(-n))/2 for n in range(14))
print("Exact symmetric embedding and Chebyshev exterior identities: PASS")
for n in range(1,40):
 m=(n-1)//2
 assert 2*m+1<=n
print("Squared approximation degree accounting: PASS")
