from fractions import Fraction as F

assert 8*9+2*F(22,7)+1 < 80
assert 8*F(13,2)+F(22,7) < 60
assert F(1,2)/20+F(60,20**2) == F(7,40)
lam=F(3,8); eps=F(1,10000)
assert eps*3 < F(1,16)
assert F(4,3)*F(3,8)/F(1,4)+F(16,3)*F(7,16)*F(11,16)/F(1,4)**2 < 32
bulk_margin=F(5,8)-32*3*eps-180*32*F(7,40)*eps
assert bulk_margin > 0
# t=r-1, rho=t²(1-t)². h=rho*(t-1/2).
rho=[0,0,1,-2,1]
h=[F(0)]*6
for j,v in enumerate(rho):
    h[j]-=F(v,2); h[j+1]+=v
I=lambda a: sum(v/F(j+1) for j,v in enumerate(a))
assert I(h)==0 and I([0]+h)==F(1,840)
mass=I(rho)
assert mass==F(1,30) and 1-2*lam==F(1,4)
for m in [F(100),100+mass]:
    G=m*lam
    K=m*F(5,8)
    assert 4*G*(3*K+G)/(3*K+4*G)==m
print("density mass =",mass,"; zero-mean variation first moment =",I([0]+h))
print("matched endpoint Poisson ratio =",1-2*lam)
print("provable lower bound on upper-bank bulk-to-normal imaginary ratio =",bulk_margin)
print("PASS")
