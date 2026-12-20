from fractions import Fraction as Q
tau,E=Q(1,10),Q(5,2)
xx=tau+E*Q(9,25)
zz=3*tau+E*Q(16,25)
xz=E*Q(12,25)
curved=zz-xz*xz/xx
straight=3*tau+E
a=1/(Q(2,3)+1/curved)
b=1/(Q(2,3)+1/straight)
assert (curved,straight)==(Q(23,50),Q(14,5))
assert (a,b)==(Q(69,196),Q(42,43))
assert straight/curved>6 and b/a>Q(27,10)
print("critical normal spring: curved",curved,"straight",straight)
print("exterior unit-displacement energy: curved",a,"straight",b)
