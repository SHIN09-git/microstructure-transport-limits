from fractions import Fraction as F
from collections import Counter
N=12;S={0,1,4,6};T={0,1,3,7}
pairs=lambda A:Counter((j-i)%N for i in A for j in A)
trip=lambda A:Counter(((j-i)%N,(k-i)%N) for i in A for j in A for k in A)
assert pairs(S)==pairs(T)
s,t=trip(S),trip(T)
D={k:s[k]-t[k] for k in set(s)|set(t) if s[k]!=t[k]}
assert len(D)==48 and all(0<j<N and 0<k<N for j,k in D)
for n in range(1,24):
 z=F(n,24)
 P=sum(w*(z**(j+k)+z**(24-j-k)) for (j,k),w in D.items())
 Q=sum(w*(z**(12+j-k)+z**(12-j+k)) for (j,k),w in D.items())
 common=(1-z)**4*(1+z)**2*(z*z+1)*(z*z-z+1)*(z*z+z+1)**2
 assert P==-2*z**4*common*(z*z+z+1)<0
 assert Q==-2*z**3*common*(z**4-z*z+1)<0
print('pair counts match; 48 directed triple entries differ')
print('both factorizations exact by 23 rational interpolation points')
print('PASS')
