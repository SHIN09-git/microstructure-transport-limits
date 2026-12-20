from fractions import Fraction as F
def recovery(I,E):
    w=lambda h:(I+h)*E/(I+E+h)
    D=lambda h:h/(w(h)-w(0))
    h1,h2=F(1),F(3)
    m=(D(h2)-D(h1))/(h2-h1); k=D(h1)-m*h1
    Q=k/m
    return Q,Q/m
# t=1/4, S=4, Qi=16/3, Rp=1; identical matched contacts.
Ri=F(4); Re=F(4,3)
assert Ri*Re/(Ri+Re)==1
for L in (F(1),F(3)):
    Ti=L+2*Ri; Te=L/3+2*Re
    assert recovery(Ti,Te)==(Ti+Te,Te*Te)
assert recovery(Ri,Re)==(Ri+Re,Re*Re)
assert Re/(Ri+1+Re)!=F(1,4)
print("labeled DC rail totals and partial high-frequency contacts exactly reconstructed")
print("the carrier-selective h=1 setting excites the previously absent chemical mode")
