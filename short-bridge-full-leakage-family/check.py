from fractions import Fraction as Q
tau,mu,L,C=Q(1,10),Q(1),Q(3),Q(5,2)
fractions=[(Q(64,100),Q(5,4)),(Q(27,100),Q(5,3))]
geom=[w*(s*s-1)/s for w,s in fractions]
assert geom[0]==geom[1]
decrements=[]
for w,s in fractions:
 X=1/s**2; alpha=C/s
 decrements.append(w*alpha*(1-X)/(tau*mu**2*(tau+alpha*((1-X)/mu+X/L))))
d1,d2=decrements
assert d1>d2
A=1/(1/(tau*mu)-(d1+d2)/2)
Bx,By=1/(1/(tau*mu)-d1),1/(1/(tau*mu)-d2)
assert (A,Bx,By)==(Q(28985,205988),Q(935,5894),Q(155,1226))
print("equal area-normal weights:",*geom)
print("tangential springs:",A,A,"versus",Bx,By)
