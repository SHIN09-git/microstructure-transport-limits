from fractions import Fraction as Q
for j in (2,3,4,5):
    N=j**4
    k=N//2
    trace=Q(j,2**k)
    corrected=3*trace
    assert corrected<1 and trace>0
    print(N, "tentative <=",trace,"corrected <=",corrected,"distance scale",Q(1,j*j))
print("PASS")
