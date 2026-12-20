from fractions import Fraction as Q
def sn(k):
 return [0,1,0,-1][k%4]
def cs(k):
 return [1,0,-1,0][k%4]
for n in range(2,102,2):
 M=n+4
 assert M-1>n+2 and M+1>n+2
 int_prod=lambda j:(Q(sn(M-j),M-j)-Q(sn(M+j),M+j))/2
 exact=(3*int_prod(1)-int_prod(3))/4
 assert exact==-cs(M)*(Q(3*M,4*(M*M-1))+Q(M,4*(M*M-9)))
 assert Q(1,M)<abs(exact)<Q(2,M)
print("50 orthogonal-degree and exact half-mass checks: PASS")
for A in (Q(1,3),Q(7,63),Q(9,2)):
 for ratio in (Q(1,9),Q(1,7),Q(1,2)):
  B=ratio*A
  u,v=A/(A-B),-B/(A-B)
  assert u+v==1 and u*B+v*A==0
  assert abs(u)+abs(v)<=3
print("Exact two-scale trace cancellation: PASS")
