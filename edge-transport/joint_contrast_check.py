from fractions import Fraction as Q
from math import gcd
for q in (3,5,9,17,33):
 N=q*q; gam=Q(q); h=Q(1,N**8)
 assert gam/N==1/gam
 trace2=gam*h*h/N**4
 rank2=gam/N**2
 assert gam*trace2 < gam*rank2
 assert (gam/N)**2==Q(1,N)
 assert gam*h < gam/N
 print('N=%4d gamma=%2d rank relative energy<=1/N, aligned extra gamma^2/N^2=1/N'%(N,q))
# Exact averaging coefficient in the row L2 estimate: each row window is repeated N times but given weight 1/N^2.
for N in (3,11,33):
 assert Q(1,N)*Q(N,N*N)==Q(1,N*N)
print('scaling arithmetic only: segmented capacity and continuum variational bounds remain analytic')
