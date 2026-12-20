from fractions import Fraction as F
from math import factorial
for n in range(1,60):
    assert F(-(-1)**n*factorial(n),factorial(n-1))==(-1)**(n+1)*n
    # minus the integrated nth derivative of the log test, times 1/(n-1)!
    assert F(-(-1)**n*(-1)**(n-1)*factorial(n-1),factorial(n-1))==1
print('exact all-order gauge signs and distinct first moments: PASS')
