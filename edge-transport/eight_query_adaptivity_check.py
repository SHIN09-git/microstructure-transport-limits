from fractions import Fraction as Q
from itertools import product

k=8
d=Q(1,17*1080)
p=Q(1,10)
e=Q(1,5)
words=list(product((0,1),repeat=k))
def parity(w): return (-1)**sum(w)
delta={w:parity(w)*d for w in words}
for j in range(k):
    for w in product((0,1),repeat=j):
        assert sum(delta[w+tail] for tail in product((0,1),repeat=k-j)) == 0
print('all proper marginals vanish, orders 0 through',k-1)
tv=sum(map(abs,delta.values()))/2
assert tv==2**(k-1)*d
v=delta.copy()
for i in range(k):
    v={w:(1-p)*v[w]+p*v[w[:i]+(1-w[i],)+w[i+1:]] for w in words}
assert all(v[w]==delta[w]*(1-2*p)**k for w in words)
print('noiseless TV:',tv)
print('TV with independent symmetric flips:',sum(map(abs,v.values()))/2)
for i in range(k):
    for w in product((0,1),repeat=k-1):
        assert v[w[:i]+(0,)+w[i:]]+v[w[:i]+(1,)+w[i:]]==0
print('TV with independent symmetric flips and reported erasures:',(1-e)**k*sum(map(abs,v.values()))/2)
