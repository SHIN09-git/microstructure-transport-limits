from fractions import Fraction as F
I=[F(7)+3*F(2)**k+F(2)**(-k) for k in range(5)]
J=[I[k+2]-2*I[k+1]+I[k] for k in range(3)]
assert min(J)>0
assert (J[0]+J[2])/(2*J[1])==F(5,4)
assert all(I[k+1]<(I[k]+I[k+2])/2 for k in range(3))
print('invariants:',*I)
print('second differences:',*J)
print('recovered cosh: 5/4; proportional-rate control:')
I0=[F(11)]*5
assert all(I0[k+2]-2*I0[k+1]+I0[k]==0 for k in range(3))
print('PASS')
