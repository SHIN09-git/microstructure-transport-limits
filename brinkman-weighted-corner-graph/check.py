from fractions import Fraction as F
def star(c,w):
    m=sum(a*b for a,b in zip(c,w))/sum(w)
    radial=sum(b*(a-m)**2 for a,b in zip(c,w))
    pair=sum(w[i]*w[j]*(c[i]-c[j])**2 for i in range(len(c)) for j in range(i))/sum(w)
    assert radial==pair
    return m,radial
for d in (F(0),F(1,2),F(1)):
    q=2*star((d,F(0)),(F(1,2),F(1,2)))[1]+2*star((d-1,F(0)),(F(1,2),F(1,2)))[1]
    assert q==F(1,4)+(d-F(1,2))**2
    print('checker difference',d,'Q/pi',q)
m,q=star((F(0),F(1),F(2)),(F(1,3),F(1,2),F(2,3)))
assert m==F(11,9) and q==F(25,27)
print('unequal three-sector star: minimizer',m,'Q/pi',q)
