from fractions import Fraction as F
u=[F(1,2),F(2,3)]
b=F(1,5)
V=lambda c,r: r*(1-r)-c*(1-r)**2
assert V(b,u[0])==V(b,u[1])==F(1,5)
# Both selected b lie strictly inside the positive continuous b range (0,1/4).
b1=F(1,10); b2=F(2,9)
assert 0<b1<b2<F(1,4)
for r in u:
    dd=(V(b1,r)-V(b2,r))/(b2-b1)
    assert dd==(1-r)**2
    G=1/(1-r); M=G/r; alpha=F(1,2)/r
    assert M-4*G/3>0 and 1-alpha*alpha/M>0
    print("u, alpha, G, K, c:",r,alpha,G,M-4*G/3,1-alpha*alpha/M)
print("single confined read crossing V =",V(b,u[0]))
print("two distinct confined readouts remove the ambiguity")
print("PASS")
