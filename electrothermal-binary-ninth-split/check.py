from fractions import Fraction as F
from itertools import product
from collections import Counter
N=36
S={0,1,2,3,4,5,7,10,12,15,19,20,22,23,24,25,27,28}
T={0,1,2,3,4,5,6,9,14,17,18,19,21,22,24,26,27,29}
def counts(A,k):
 out=Counter()
 for a in A:
  for z in product(A,repeat=k-1):
   w=tuple((t-a)%N for t in z)
   out[min(w,tuple(-u%N for u in w))]+=1
 return out
assert all(counts(S,k)==counts(T,k) for k in (1,2,3,4))
assert [sum(all((i+j)%N in A for j in (1,3,5)) for i in A) for A in (S,T)]==[4,3]
assert not any({(sgn*a+b)%N for a in S}==T for sgn in (-1,1) for b in range(N))
def kernel(x):
 w=[F(1),F(x,2)]
 for i in range(2,1+N//2): w.append(x*w[-1]-w[-2])
 den=x*w[-1]-2*w[-2]
 return [w[N//2-min(j,N-j)]/den for j in range(N)]
def co(A,s):
 r=[1+(j in A) for j in range(N)];u=list(map(F,r));ans=[]
 for p in range(1,5):
  g=kernel(3+2*p*s)
  u=[r[j]*sum(g[(j-k)%N]*u[k] for k in range(N)) for j in range(N)]
  ans.append(sum(u))
 return ans
truth={0:F(-2593732735,387005921604),1:F(-12835443425945604685053726565864,41645097450286410267227980908191358135)}
for s in truth:
 d=[a-b for a,b in zip(co(S,s),co(T,s))]
 assert d==[0,0,0,truth[s]]
 print('s',s,'exact ninth contrast',d[-1])
print('PASS')
