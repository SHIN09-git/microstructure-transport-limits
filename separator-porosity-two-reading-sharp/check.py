
from fractions import Fraction as F
from math import comb
t0=F(16,25);a=F(1,4);b=F(1,5);c=1-t0
def f(t,u): return t*u/(1-(1-t)*u)
U=(1-t0*a/b)/c; W=(a-b)/(c*(1-b))
L=[(F(0),1-a/U),(U,a/U)]
R=[(W,(1-a)/(1-W)),(F(1),1-(1-a)/(1-W))]
for P in [L,R]:
    assert sum(w for u,w in P)==1 and all(0<=w<=1 and 0<=u<=1 for u,w in P)
    assert sum(w*u for u,w in P)==a
    assert sum(w*f(t0,u) for u,w in P)==b
print("two endpoint-supported measures reproduce both measured moments exactly")
for t in [F(9,25),F(16,25),F(81,100),F(1)]:
    lval=sum(w*f(t,u) for u,w in L);rval=sum(w*f(t,u) for u,w in R)
    lo=min(lval,rval);hi=max(lval,rval)
    assert (lval<=rval if t<t0 else lval>=rval if t>t0 else lval==rval)
    if t not in [t0,F(1)]:
        d=1-t
        # Prediction difference at the target pole recovers the sign of kappa.
        pole=1/d
        val=t*pole*(1-c*pole)
        kl=val/(pole*(pole-U)**2)
        kr=val/((pole-1)*(pole-W)**2)
        assert (kl>0 and kr>0) if t<t0 else (kl<0 and kr<0)
        for j in range(21):
            u=F(j,20)
            left=kl*u*(u-U)**2
            right=kr*(u-1)*(u-W)**2
            assert (left>=0>=right) if t<t0 else (left<=0<=right)
    print(f"t={float(t):.2f}: sharp moment bracket [{float(lo):.8f}, {float(hi):.8f}]")
old_hi=F(9,25)+(1-F(9,25))*(b/a-t0)/(1-t0)
new_hi=max(sum(w*f(F(9,25),u) for u,w in P) for P in [L,R])/a
assert new_hi<old_hi
print(f"normalized upper at t=.36: pore-budget {float(new_hi):.8f}, unbudgeted {float(old_hi):.8f}")
