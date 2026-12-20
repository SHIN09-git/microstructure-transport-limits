from fractions import Fraction as F
def data(t,Q,delta):
    S=F(4); A=S*t*(1-t); D=F(1); p=[1/(A*x) for x in Q]
    a=[t+x for x in delta]; w=[x*x/A for x in delta]
    assert all(0<x<1 for x in a) and sum(x*y for x,y in zip(Q,delta))==0
    return A,D,p,w,sum(x*y*(1-y) for x,y in zip(Q,a))
j=data(F(1,2),(F(1),F(2)),(F(1,4),-F(1,8)))
k=data(F(1,5),(F(25,16),F(25,8)),(F(1,5),-F(1,10)))
assert j[0]==1 and k[0]==F(16,25)
assert j[1:]==k[1:] and j[-1]==F(21,32)
assert j[2]==[1,F(1,2)] and j[3]==[F(1,16),F(1,64)]
# With opposite delta signs, v=(-1/4,-1/8) for both.
assert (-F(1,5)/F(4,5),-F(1,10)/F(4,5))==(-F(1,4),-F(1,8))
print("identical Q-normalized endpoint spectra, contact sum 21/32")
print("fractions 1/2 and 1/5, both nonzero chemical dispersion")
