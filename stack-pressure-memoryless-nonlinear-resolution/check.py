from fractions import Fraction as F
for s in map(F,('1/4','1/2','1','5/2','3','8')):
    amplitude=s/max(s+F(1,2),3*s/2+F(1,4))
    slew=s/max(s+F(3,2),3*s/2+F(1,4))
    assert amplitude>=slew
    assert (s+F(1,2)>=3*s/2+F(1,4))==(s<=F(1,2))
    assert (s+F(3,2)>=3*s/2+F(1,4))==(s<=F(5,2))
    print('s',s,'raw memoryless amplitude',amplitude,'raw memoryless slew',slew)
