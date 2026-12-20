from fractions import Fraction as F
row = [F(9,5),F(12,5),F(9,5)]
mean = sum(row)/3
v = sum((x-mean)**2 for x in row)
assert mean == 2 and v == F(6,25)
assert v/4 == F(3,50) and v/36 == F(1,150)
print("interaction mean in units of 1/(2pi):",mean)
print("centered row-sum square times pi^2:",v/4)
print("resistance gap coefficient times pi^2 before inverse-L difference:",v/36)
print("positive reaction penalty: 1/(B*pi) for every fixed finite B")
