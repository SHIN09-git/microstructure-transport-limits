from math import comb
def N(m,d):return comb(m+d,d)
for d in [2,3,4,6]:
 for j in [1,2,5,20,100]:
    m=2*d*j+d
    assert N(m,d)>j*(N(m+1,d)-N(m-1,d))
# One example of pointwise principal multiplication: q=xi_x*xi_y,
# dielectric symbol xi_x^2+2xi_y^2+3xi_z^2.
q={(1,1,0):1}
e={(2,0,0):1,(0,2,0):2,(0,0,2):3}
p={tuple(a+b for a,b in zip(i,j)):v*w for i,v in q.items() for j,w in e.items()}
assert p=={(3,1,0):1,(1,3,0):2,(1,1,2):3}
print('exact common-annihilator finite order budgets and principal symbol sanity check: PASS')
