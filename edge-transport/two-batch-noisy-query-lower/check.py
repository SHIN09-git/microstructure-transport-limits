from math import ceil, log
for m in (16,64,256):
    ys={0,1,m-1}
    zs={2,3}
    for shift in range(m):
        union=inter=0
        for u in range(m):
            for v in range(m):
                y=(u+shift)%m in ys
                z=(v+shift)%m in zs
                union+= y or z
                inter+= y and z
        assert union==m*(len(ys)+len(zs))-len(ys)*len(zs)
        assert inter==len(ys)*len(zs)
    n=ceil(m**1.5)
    print(m,union,inter,round(log(m*m/n),8))
from fractions import Fraction as F
for m in (16,64,256):
    n=m*4
    counts=[4 if i<n//4 else 0 for i in range(m*m)]
    g2=F(1,64)
    eps=F(1,32)
    heavy=sum(g2*d>=eps for d in counts)
    assert heavy<=sum(counts)*g2/eps
    print('heavy-list bound',m,heavy,sum(counts)*g2/eps)
