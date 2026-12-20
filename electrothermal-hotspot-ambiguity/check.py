from fractions import Fraction as F
from cmath import exp
from math import pi
N=12
w=[F(1),F(3,2)]
for i in range(2,7):w.append(3*w[-1]-w[-2])
g=[w[6-min(j,N-j)]/(3*w[-1]-2*w[-2]) for j in range(N)]
def field(S):
 r=[1+(j in S) for j in range(N)]
 return [sum(g[(i-j)%N]*r[j] for j in range(N)) for i in range(N)]
a=field({0,1,4,6});b=field({0,1,3,7})
assert max(a)==F(593,360) and max(b)==F(607,360)
assert sum(a)==sum(b)==16 and sum(x*x for x in a)==sum(x*x for x in b)==F(117797,5400)
print('binary matched variance and distinct peaks:',max(a),max(b))
p=q=[1]
for m in range(1,7):
 oldp,oldq=p,q;p=oldp+oldq;q=oldp+[-x for x in oldq]
 M=len(p);assert len(q)==M==2**m and set(p+q)<={1,-1}
 for j in range(64):
  z=exp(2j*pi*j/64);pval=sum(w*z**i for i,w in enumerate(p));qval=sum(w*z**i for i,w in enumerate(q))
  assert abs(abs(pval)**2+abs(qval)**2-2*M)<1e-8
print('Rudin-Shapiro recursion checked through 64 spatial modes')
print('PASS')
