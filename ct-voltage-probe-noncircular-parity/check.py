from fractions import Fraction as F
from itertools import product
a,b=F(1,4),F(1,8)
z={1:F(1),-1:a,-2:b}
zbar={-k:v for k,v in z.items()}
dz={k-1:k*v for k,v in z.items()}
def mul(p,q):
 s={}
 for (i,v),(j,w) in product(p.items(),q.items()):s[i+j]=s.get(i+j,F(0))+v*w
 return s
A=mul(zbar,dz)[-1]
M=mul(z,mul(zbar,dz))[-1]
assert A==F(29,32) and M==-F(5,128)
assert M/A==-F(5,116) and -M/(2*A)==F(5,232)
# Finite-mode algebra for parity conjugation. S need not commute with parity.
S=[[F(1,5),F(1,7),F(-1,9)],
   [F(1,7),F(-1,3),F(1,13)],
   [F(-1,9),F(1,13),F(1,17)]]
n=(1,2,3); P=[(-1)**i for i in n];ell=(F(1,2),F(1,3),F(-1,5))
for s in (F(1,3),F(1,5),F(1,9)):
 xneg=[[(s*P[0])**i*S[k][l]*(s*P[0])**j for l,j in enumerate(n)] for k,i in enumerate(n)]
 xrot=[[s**i*P[k]*S[k][l]*P[l]*s**j for l,j in enumerate(n)] for k,i in enumerate(n)]
 assert xneg==xrot
 for k,i in enumerate(n):
  lneg=sum(ell[l]*(F(l==k)+S[l][k])*(-s)**i for l in range(3))
  lrot=sum(ell[l]*P[l]*(F(l==k)+P[l]*S[l][k]*P[k])*s**i for l in range(3))
  assert lneg==lrot
print("PASS exact area centroid and nonzero electrical centroid 5/232")
print("PASS rotated boundary map and voltage row equal the negative-radius continuation")
