"""Exact arithmetic checks for the slab specialization and quantile signs."""
from fractions import Fraction as F

eta = F(1, 100)
w = (F(1, 2), F(1, 2))

def slab(p):
    a = [eta + (1-eta)*x for x in p]
    r = [1/eta - (1/eta-1)*x for x in p]
    return ((1/sum(x*y for x,y in zip(w,r)),
             1/sum(x/y for x,y in zip(w,a))),
            (sum(x/y for x,y in zip(w,r)),
             sum(x*y for x,y in zip(w,a))))

uniform = slab((F(1,4),)*2)
mixed = slab((F(0), F(1,2)))
pure = slab((F(0), F(1)))
assert uniform[0] == uniform[1]
assert mixed[0][0] == uniform[0][0] < mixed[0][1] < uniform[0][1]
assert uniform[1][0] < mixed[1][0] < mixed[1][1] == uniform[1][1]
assert all(l == r for l,r in pure)

values = [F(1), F(4), F(9)]
top = F(9) + F(1,2)*4
bottom = F(1) + F(1,2)*4
assert (top, bottom) == (11, 3)
for contrast in (uniform, mixed, pure):
    print(*(f"[{l}, {u}]" for l,u in contrast))
print("top(3/2) =", top, "bottom(3/2) =", bottom)
