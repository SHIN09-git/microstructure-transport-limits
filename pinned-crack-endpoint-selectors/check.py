from fractions import Fraction as F
from math import cosh,sinh,sqrt

B=F(5,8); ae=F(2)
weak=F(4,5); strong=1-weak
w2=F(6,5)**2/3
assert w2==F(12,25)
mean_v=-w2/(2*ae)
# weak arc v=v_min+6(y-.4)^2, strong arc v=v_min+6/5-24(y-.9)^2
mean_excess=weak**3/2+F(6,5)*strong-2*strong**3
vmin=mean_v-mean_excess
assert vmin==F(-3,5)
target=-vmin*B*B
assert target==F(15,64)
print('the resistance-coordinate coefficient equals -15/64 exactly')

def mult(A,B):
    return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B)) for row in A)
def mat(a,x):
    c=cosh(x);b=sinh(x)
    return ((c,b/a),(a*b,c))
def E(lam):
    U=mat(1,.25/lam); V=mat(4,.5/lam)
    P=mult(U,mult(V,U)); t=P[0][0]+P[1][1]
    return sqrt((t-2)*(t+2))/(2*P[0][1])
old=None
for L in (4,8,16,32):
    val=(2-E(L))*L*L
    err=abs(val-float(target))
    assert err<.01 and (old is None or err < old/2)
    old=err
    print(f'lambda={L}: scaled gap approaches the exact coefficient')
