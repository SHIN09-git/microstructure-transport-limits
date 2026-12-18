from fractions import Fraction as Q
t=Q(1,100); eps=30*t
assert 27*t<eps<1
gamma2=Q(5*10**6)/(Q(22,7)*Q(463,60))
assert gamma2>450**2
lo=1-eps; hi=1+eps
assert lo/hi==Q(7,13)
ratio=Q(903*25,313)*(lo/hi)**3
assert ratio>11
print('map derivative upper 27*tau <',eps)
print('gamma squared lower',gamma2)
print('independent full-tensor limiting lower ratio',ratio,'> 11')
