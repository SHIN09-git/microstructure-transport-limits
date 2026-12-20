from fractions import Fraction as F
for y in [F(3,2),F(2),F(7,3)]:
    x=(y+1/y)/2
    t=(y-1/y)/2
    p,c=F(0),F(1)
    for n in range(1,21):
        assert t*c==(y**n-y**(-n))/2
        p,c=c,2*x*c-p
a,b=F(7,3),F(3,2)
x=[(y+1/y)/2 for y in [a,b]]
w=[(a-1/a)/2,-(b-1/b)/2]
assert sum(wj/((y-1/y)/2) for wj,y in zip(w,[a,b]))==0
assert x[0]>x[1]>1
print('exact layer-jump Chebyshev recurrence and collar constraint checks: PASS')
