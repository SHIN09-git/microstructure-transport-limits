from math import prod, exp, log, sqrt
for d,a,y in ((2.,.4,.2),(3.,.02,-.02),(.1,1.,-1.)):
    sig=sqrt(d)
    ell=-((y-a)**2-(y+a)**2)/(2*sig**2)
    assert abs(ell-2*a*y/d)<1e-13
for M in (16,1024,65536):
    vals=[0.,log(M)]*(M//2)
    avg=sum(vals)/M
    p=[1/(1+exp(v)) for v in vals]
    assert sum(p)>=M/2*exp(-avg)
    assert prod(1-r for r in p)<=exp(-sum(p))+1e-200
for N in (10**3,10**6,10**9):
    sig=.7
    h=(sig**2*log(N)/N)**.2
    assert abs(N*h**5/(sig**2*log(N))-1)<1e-13
print('normal likelihood, posterior all-correct bound and fifth-power balance: PASS')
