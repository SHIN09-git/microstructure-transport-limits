from fractions import Fraction as F
mat=lambda m:tuple(tuple(F(v) for v in r) for r in m)
def add(A,B): return tuple(tuple(x+y for x,y in zip(r,s)) for r,s in zip(A,B))
def sc(A,t): return tuple(tuple(t*x for x in r) for r in A)
def mul(A,B): return tuple(tuple(sum(x*y for x,y in zip(r,s)) for s in zip(*B)) for r in A)
def inv(A):
    (a,b),(c,d)=A
    return sc(mat([[d,-b],[-c,a]]),1/(a*d-b*c))
def chain(*L):
    T=L[0]
    for M in L[1:]:T=mul(T,M)
    return T
E0=mat([[2,0],[0,1]]); E1=mat([[1,1],[1,1]])
assert mul(E0,E1)!=mul(E1,E0)
for t in [F(1,10),F(1,2),F(1)]:
    E=add(E0,sc(E1,t))
    A=add(sc(E0,t),sc(E1,t*t/2))
    B=add(sc(E0,t*t/2),sc(E1,t**3/3))
    U=add(sc(A,t),sc(B,-1))
    Ai=inv(A); Ui=inv(U); V=sc(E,t)
    direct=add(sc(E,t*t),add(sc(chain(V,Ai,B),-1),add(chain(B,Ai,E,Ai,B),sc(chain(B,Ai,V),-1))))
    compact=chain(U,Ai,E,Ai,U)
    assert direct==compact and chain(A,Ui,compact,Ui,A)==E
Q=mat([[F(19,4),F(-9,4)],[F(-9,4),F(7,4)]])
J=mat([[-2,1],[-4,1]])
assert add(mul(mat(list(zip(*J))),Q),mul(Q,J))==mat([[-1,0],[0,-1]])
print("noncommuting exact ordered derivative and reconstruction verified")
print("stable scalar Jacobian applies in each symmetric matrix coordinate")
print("PASS")
