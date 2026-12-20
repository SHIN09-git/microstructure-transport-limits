from fractions import Fraction as Q
g2=Q(6)
p=Q(9,4)
root=Q(3,2)
kappa=g2*root
C=g2/root
assert (kappa,C)==(9,4) and kappa*C==g2**2 and kappa/C==p
q1,q2=Q(1,4),Q(9,4)
Q0=Q(5,7)
W1,W2=Q0+q1*p,Q0+q2*p
assert (W2-W1)/(q2-q1)==p and W1-q1*p==Q0
obs=[(Q(0),Q(1)),(Q(0),Q(2)),(Q(1),Q(1)),(Q(3,2),Q(1,3))]
gamma_squared=set()
for k,omega in obs:
    v=(k*k,omega*C/kappa)
    assert v[1]>0
    gamma_squared.update((v,(v[0],-v[1])))
assert len(gamma_squared)==2*len(obs)
print('thermal coordinates: κ=9, C=4; g²=6, κ/C=9/4')
print('distinct modal weights reconstruct p=9/4 and Q0=5/7')
print('finite complex sample modes plus all conjugates have 8 distinct squared exponents')
print('PASS exact arithmetic; not an inverse solver or experiment')
