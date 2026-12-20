from fractions import Fraction as F
for q in map(F,('1/11','2/5','9/10')):
 coth=lambda z:(1+z)/(1-z)
 tanh=lambda z:(1-z)/(1+z)
 assert tanh(q)+coth(q)==2*coth(q*q)
assert 2*4+8==4*4 # pi R squared units
assert 2*F(4,3)+8==F(4,3)*8 # pi R cubed units
a=[None,F(1,2)]
for k in range(1,15):
 a.append(((k-1)*a[k]+sum(a[j]*a[k+1-j] for j in range(1,k+1)))/2)
assert a[1:5]==[F(1,2),F(1,8),F(1,8),F(25,128)] and all(v>0 for v in a[1:])
A=[(F(2),F(3,5)),(F(4),F(2,5))]
B=[(F(1),F(1,10)),(F(3),F(9,10))]
mom=lambda X,k:sum(w*r**k for r,w in X)
assert all(mom(A,k)==mom(B,k) for k in (-1,0,1))
assert mom(A,3)-mom(B,3)==6
print('exact plane + sphere alias; same fixed-D area and volume')
print('cylinder coefficients first four:',*a[1:5])
print('pure-sphere moment controls',*(mom(A,k) for k in (-1,0,1)),'cubic gap',6)
print('PASS')
