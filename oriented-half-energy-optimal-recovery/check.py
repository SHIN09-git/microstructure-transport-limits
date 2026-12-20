from fractions import Fraction as Q
def mm(p,q):
    return tuple(tuple(sum(p[i][k]*q[k][j] for k in range(2)) for j in range(2)) for i in range(2))
n=0
for a in map(Q, range(1,9)):
 for z in map(Q, range(1,12)):
  u=a-z*z/a
  assert (2*a-u)**2==u*u+4*z*z and 2*a-u>0
  n+=1
print("Rational positive-root checks:", n)
J=((1,0),(0,-1))
for p in range(2,31):
 for b in range(1,8):
  c=Q(p*p-1,b)
  P=((p,b),(c,p))
  assert mm(J,mm(((p,-b),(-c,p)),J))==P
print("Equal-diagonal transfer reflection: PASS")
for beta in (Q(1,7),Q(1,3),Q(1,2),Q(2,3),Q(1)):
 assert 1-(2*(beta+1)+1)/(2*beta+3)==0
 assert (beta+1)/(beta+1)==1
 assert beta/(2*beta+3)>beta/(2*beta+5)
print("One-derivative rate balance: PASS")
