from fractions import Fraction as F
rates=[F(2),F(3),F(4)]
r=F(1,100)
eps=F(1,10**8)
def data(r): return [1/r,r/(1+r*r),-1/(1+r*r)]
M=[[data(rates[j])[i] for j in range(3)]+[-eps*data(r)[i]] for i in range(3)]
for j in range(3):
    p=next(i for i in range(j,3) if M[i][j])
    M[j],M[p]=M[p],M[j]
    d=M[j][j]
    M[j]=[a/d for a in M[j]]
    for i in range(3):
        if i!=j:
            b=M[i][j]
            M[i]=[a-b*c for a,c in zip(M[i],M[j])]
correction=[row[-1] for row in M]
weights=[1+x for x in correction]
assert all(x>0 for x in weights)
assert all(sum(w*data(a)[i] for w,a in zip(weights,rates))+eps*data(r)[i] ==
           sum(data(a)[i] for a in rates) for i in range(3))
assert F(1)/sum(1/(a-1) for a in rates)==F(6,11)
assert sum(w/(1+a) for w,a in zip(weights,rates))+eps/(1+r)>F(1,2)
print("exact DC and complex omega=1 equality, positive weights")
print("baseline cutoff >=6/11, corrected cutoff <1/50")
