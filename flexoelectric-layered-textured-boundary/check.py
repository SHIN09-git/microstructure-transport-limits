from fractions import Fraction as F
for Y in [F(2),F(3,2),F(7,3)]:
 for w in [F(1),F(6,5),F(5,4)]:
  assert 1<=w<=Y
  for n in range(1,15):
    t=Y**n; y=w**n
    den=t-1/t
    top=(y+1/y)/den
    bot=(t/y+y/t)/den
    assert t*top-bot==y
    assert bot-top/t==1/y
print('exact two-face exponential-moment spatial readout identities: PASS')
