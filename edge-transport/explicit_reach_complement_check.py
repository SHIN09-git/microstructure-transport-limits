#!/usr/bin/env python3
from fractions import Fraction as F
from math import factorial, ceil,log
r,a,l,t1,t2=map(F,['.0002','.00014','.3357','.0588','.07535'])
delta=F('.000025');sigma=r/8;p=F('.000024');eps=p/4;rn=eps/4
b=1-a-l-2*t1-2*t2
c=(F(1,2)-a*r-l*(1-r)-t1*r-t2*(1-r))/(b+t1+t2)
assert c==F(4945579,29445000)
assert all(v>0 for v in [r,a,l,t1,t2,b,p,eps]) and r<c<1-r
s1=(c-r)/t1;s2=(1-r-c)/t2
assert max(s1,s2)<12 and p+3*eps+rn<a/2-delta and l>2*delta
assert 3*eps/2<r/2-sigma and F(3,2)*eps-rn>eps
assert F('.9')**2<1-(p/4/(p-F(3,2)*eps))**2
assert F('.6')**2<F('.9')**2/2
remote=max(12/delta,2/sigma); core=max(2/sigma,4/p)+2/eps
H=max(remote,core); reach=F('.6')/H
assert H==500000 and reach==F('.0000012')<rn

def log_up(x):
    z=F(ceil(100000*log(float(x)))+1,100000)
    assert z>0 and sum(z**j/factorial(j) for j in range(80))>x
    return z
R=a/r+l/(1-r)+b/c+2*(1+s1*s1/12)/s1*log_up(c/r)+2*(1+s2*s2/12)/s2*log_up((1-r)/c)
z=1-4*(p+3*eps)
η=F(1,500); kA=z/R; kB=(η+(1-η)*r)/(l-2*delta)
ratio=kA/kB
assert ratio>F('10.22')
print('mid plateau',c,'sharp slope bounds',s1,s2,'rod support',p+3*eps,'constant plateau halfwidth',a/2-delta)
print('Hessian core and outer',core,remote,'gradient lower',F('.6'),'reach',reach)
print('contrast',1/η,'retained z fraction',z,'long plateau',l-2*delta,
      'A lower',f'{float(kA):.12f}','B upper',f'{float(kB):.12f}','ratio lower',f'{float(ratio):.12f}')
