from math import log
for b in (2,3,4):
    # Use t = log M; compare log(M*lambda/s) in logarithmic units.
    t=1e9
    def L(j):
        ans=t
        for _ in range(j-1): ans=log(ans)
        return ans
    c=.001
    k=.02
    for j in range(2,b):
        lhs=log(k*L(b-j)/(c*L(b-1)))
        assert lhs>0
        print(b,j,round(lhs/L(b-j+1),6))
    assert t-log(c*L(b-1))>t/2
print('fixed-b hierarchy scale checks passed')
