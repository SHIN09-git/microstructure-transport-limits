from fractions import Fraction as Q
tau=Q(1,50); eps=24*tau
assert (Q(13,4)+20)*tau < eps < 1
assert (1-eps)/(1+eps)==Q(13,37)
assert Q(70*10**6)/(Q(22,7)*Q(463,60))>1650**2
assert Q(3303*25,313)*Q(13,37)**3>11
assert Q(12,10)*Q(1,1000)<Q(1,32)
print('exact pitch collar, derivative, gamma and uniform ratio arithmetic passed')
