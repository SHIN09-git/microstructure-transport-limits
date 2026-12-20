from fractions import Fraction as F
p=F(2,5);h0=F(3,4);r=1-h0;F0=F(11,20)
M=F0/r;N=1-h0*(1-p);m=1/N;v=M/N-m*m
l,u=F(1),1/r
assert 0<v<(m-l)*(u-m)
def law(a,b):
 w=(m-a)/(b-a)
 return [(a,1-w),(b,w)]
Q=[law(l,m+v/(m-l)),law(m-v/(u-m),u)]
def convert(Q):
 return [((1-1/y)/h0,N*y*w) for y,w in Q]
Ls=list(map(convert,Q))
def Fh(L,h):return sum(w*(1-h)/(1-h*t) for t,w in L)
for L in Ls:
 assert sum(w for t,w in L)==1 and sum(t*w for t,w in L)==1-p
 assert Fh(L,h0)==F0
def slope(L):
 return r/F0*sum(w*(1-t)/(1-h0*t)**2 for t,w in L)
q2=(1-F0)/(1-r)
assert sorted(map(slope,Ls))==[r*q2*q2/(F0*p),1-(1-q2)**2/(F0*(1-p))]
assert (Fh(Ls[0],F(4,5))-Fh(Ls[1],F(4,5)))*(Fh(Ls[0],F(1,3))-Fh(Ls[1],F(1,3)))<0
print("exact anchor/mass reproduction, crossing prediction bounds and slope endpoints")
print("PASS")
