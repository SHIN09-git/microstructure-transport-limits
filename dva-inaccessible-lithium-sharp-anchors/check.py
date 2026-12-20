from fractions import Fraction as F
def cplus(cminus): return (1-2*cminus)/3
zs=(F(0),F(1,4))
cps=[cplus(c) for c in zs]
assert all(0<=c<=1 for c in cps)
for c,d in zip(zs,cps):
    assert F(2)+2*c+3*d==3
lo,hi=sorted(F(7,20)-d for d in cps)
assert (lo,hi)==(F(1,60),F(11,60))
lo2,hi2=lo-F(1,10),hi-F(1,10)
assert (lo2,hi2)==(F(-1,12),F(1,12))
print('one initial synthetic anchor: interval [1/60, 11/60]; second example [-1/12, 1/12]')
# first absolute anchor (2,3), second (2,2), target offset row (1,4)
v1,v2=F(3),F(-5,2)
assert (2*v1+2*v2,3*v1+2*v2)==(1,4)
eps1,eps2=F(1,100),F(1,200)
assert abs(v1)*eps1+abs(v2)*eps2==F(17,400)
print('exact independent anchor-error envelope: 17/400 for the illustrative target')
for u,v in ((266,486),(246,453),(270,302),(246,283)):
    assert F(u,v)<1
print('printed reference ratios: '+', '.join(f'{u/v:.4f}' for u,v in ((266,486),(246,453),(270,302),(246,283))))
