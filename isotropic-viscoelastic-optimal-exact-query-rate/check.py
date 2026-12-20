from fractions import Fraction as F
k=F(1,10); w=F(1,3)
D=(w-k)/(1-k*w)
p=lambda a:(w-a)/(1-w*a)
assert D==F(7,29)
for j in range(11):
    y=k*j/10
    assert p(y)>=D
assert p(0)>p(k/2)>p(k)
assert F(1,1)/(1-w*k)>0
print("exact endpoint pseudohyperbolic factor 7/29, minimum over accessible grid")
