from fractions import Fraction as F

def mul(x,y):return [[sum(a*b for a,b in zip(r,c)) for c in zip(*y)] for r in x]
def T(x):return list(map(list,zip(*x)))
def det(x):return x[0][0]*x[1][1]-x[0][1]*x[1][0]
def inv(x):
 d=det(x);return [[x[1][1]/d,-x[0][1]/d],[-x[1][0]/d,x[0][0]/d]]
def sc(s,a):return [[s*x for x in r] for r in a]
def add(x,y):return [[a+b for a,b in zip(r,s)] for r,s in zip(x,y)]
D=lambda x:[[x,F(0)],[F(0),1/x]]
def tr(x):return x[0][0]+x[1][1]
S=[[F(2,3),F(-1,4)],[F(1,6),F(3,7)]]
p=F(5,6)
for A,B,N1,N2 in [(F(7),F(2),F(1),F(3)),(F(3),F(5),F(2,3),F(4,5)),(F(1),F(1),F(3,2),F(3,2))]:
 Hm=sc(1/N1,mul(mul(S,D(A)),T(S)))
 Hp=sc(1/N2,mul(mul(S,D(B)),T(S)))
 Q=mul(inv(Hm),Hp)
 ge=(N1/N2*B/A,N1/N2*A/B)
 assert tr(Q)==sum(ge) and det(Q)==ge[0]*ge[1]
 Zp=add(sc(p,Hp),sc(1-p,Hm));Zm=add(sc(p,Hm),sc(1-p,Hp))
 assert sc(1/(2*p-1),add(sc(p,Zp),sc(-(1-p),Zm)))==Hp
 assert sc(1/(2*p-1),add(sc(p,Zm),sc(-(1-p),Zp)))==Hm
 print('exact generalized eigenvalues',*(str(x) for x in sorted(ge)),'; mixture inverted')
print('Toy rational mixture only; Gaussian-interface error control is analytic.')
