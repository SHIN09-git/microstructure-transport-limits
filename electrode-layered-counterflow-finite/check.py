from fractions import Fraction as F
def mat(k,l,n=1):
    x=F(2)**(l*n)
    c,h=(x+1/x)/2,(x-1/x)/2
    return ((c,h/k),(k*h,c))
def mul(P,Q):
    return tuple(tuple(sum(P[i][k]*Q[k][j] for k in range(2))
                 for j in range(2)) for i in range(2))
def m(P):return P[1][1]/P[0][1]
def refl(v,k):return (v-k)/(v+k)
k1,k2=F(2),F(3)
v=m(mul(mat(k1,2),mat(k2,1)))
w=m(mul(mat(k2,1),mat(k1,2)))
assert v!=w
r=refl(v,k1)
tail=m(mat(k2,1))
assert 16*r==refl(tail,k1)
assert k1*(1+16*r)/(1-16*r)==tail
q=F(1,16)
g=m(mul(mat(k1,2),mat(F(7),1)))
assert abs(v-g)/k1<=4*q/(1-q)**2
print("ordered exact input responses", v, w)
print("recovered tail", tail)
print("tail masking upper bound",4*q/(1-q)**2)
