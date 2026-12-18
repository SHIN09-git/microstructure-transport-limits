from math import log
for j in (8,16,24,32):
    m=2**j; k=20; d=min(1/(32*(k+1)),1/log(4+m)**2)
    assert k*d<=1/32 and (m*d)*log(4+m)<=m
    print(j,round((k+m*d)*log(4+m)/m,8))
