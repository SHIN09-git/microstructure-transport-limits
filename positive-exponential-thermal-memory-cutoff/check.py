from fractions import Fraction as F
x=F(2,3)
k=1/(1-x)+8/(2-x)
kp=1/(1-x)**2+8/(2-x)**2
q=x/k
assert k==9 and k==x*kp and q==F(2,27)
def mul(p,q):
    out=[F(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q): out[i+j]+=a*b
    return out
assert [10*q, 2+9*q, F(3), F(1)]==mul(mul([x,1],[x,1]),[F(5,3),1])
assert F(2,3)<F(1)<F(10,9)<F(5,3)<F(2)
print("finite two-rate cutoff: x*=2/3, q*=2/27")
print("exact doubled R factor, ordered positive band and constant 1/3")
