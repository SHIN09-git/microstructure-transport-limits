from fractions import Fraction as F
from math import comb
N=16
# Projected uniform disk: even moments Catalan_j/4^j.
mu=[F(0)]*(N+1)
for j in range(N//2+1):mu[2*j]=F(comb(2*j,j),j+1)/4**j
# exp(-E log(1-t X)) with an exact ordinary-power-series recurrence.
log=[F(0)]+[mu[j]/j for j in range(1,N+1)]
m=[F(1)]
for j in range(1,N+1):m.append(sum(k*log[k]*m[j-k] for k in range(1,j+1))/j)
assert m[2]==F(1,8) and m[4]==F(5,128)
assert all(m[j]==0 for j in range(1,N+1,2))
assert all(m[j]>0 for j in range(2,N+1,2))
print('exact semicircle and Dirichlet-mean transform coefficient checks: PASS')
