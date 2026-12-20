from math import pi, sqrt,cos,sin
alpha=(sqrt(5)-1)/2
beta=pi*alpha/3
assert 0<beta<pi/2
for n in range(2,300,2):
    a=2*(cos(beta)-cos((n+1)*beta))
    b=2*(cos(beta)-cos((n-1)*beta))
    v=8*((cos(beta)*(1-cos(n*beta)))**2+(sin(beta)*sin(n*beta))**2)
    assert abs(a*a+b*b-v)<1e-11
p,q=0,1
for _ in range(17):
    p,q=q,p+q
    assert .35<q*abs(q*alpha-p)<.55
for m,n in ((1,2),(2,3),(3,5),(5,8)):
    assert m*m+m*n-n*n !=0
print('paired Herring multipliers and golden-angle small divisors: PASS')
