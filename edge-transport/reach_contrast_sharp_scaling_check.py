#!/usr/bin/env python3
from fractions import Fraction as F

for N in (9,41,101,1001):
    h=F(1,2*N); worst=F(0)
    for j in range(N):
        for i in range(N):
            k=j*N+(i if j%2==0 else N-1-i)
            z=F(1,4)+(j+F(1,2))*h
            p=F(k,N*N)
            worst=max(worst,abs(p-2*(z-F(1,4))))
    assert worst<=2*h
    assert F(1,8)/h**2==F(N*N,2)
    print('odd array N',N,'max lane index versus scaled z',worst,
          'error / h',worst/h)
main=(F('.18'),F('.82')); central=(F('.80'),F('1.20'))
assert main[1]-central[0]==central[1]-1-main[0]==F('.02')
assert main[1]-main[0]<F('.7') and central[1]-central[0]<F('.5')
print('torus patch overlap at both ends',F('.02'),'coverage, consistent local lifts')
# Numerical constants without a floating dependency: π upper 4, lower 3.
rt_over_h=F(1,100000)
h=F(1,100)
rt=rt_over_h*h
volume_bound=4*rt*rt*(F(1,4)/h**2+2)+(12*rt)**3
t=F(1,100)
strong_at_t=9*t*t*(1-10*t)
assert volume_bound<F(1,10**8)<strong_at_t
assert t<F(1,15)
print('weak volume upper for h≤.01',f'{float(volume_bound):.12g}',
      'strong comparator volume already exceeds',strong_at_t,'at t=.01')
