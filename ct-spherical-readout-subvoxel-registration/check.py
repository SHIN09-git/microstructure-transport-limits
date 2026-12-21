from fractions import Fraction as F
for j in (F(-1,10),F(0),F(1,13)):
 for r in (F(1,2),F(3,4)):
    assert ((j+r)+(j-r))/2==j
vals=[F(2**l-1,2**l) for l in range(11)]
tel=vals[0]
for l in range(1,11):
    inc=vals[l]-vals[l-1]
    tel+=F(1,2**l)*2**l*inc
assert tel==vals[-1]
assert sum(F((j+1)**2,2**j) for j in range(60))<12
# Sum equals (1+x)/(1-x)^3 at x=1/2, giving 12.
assert (1+F(1,2))/(1-F(1,2))**3==12
print('exact centered-chord recovery and masked-level telescoping')
print('quadratic per-level read costs sum to geometric cost 12')
print('PASS')
