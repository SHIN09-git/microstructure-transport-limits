from itertools import permutations, product
from math import sqrt, atanh, cosh, sinh, acosh, log
def I(n): return tuple(tuple(float(i==j) for j in range(n)) for i in range(n))
def mat(a,b,c,d): return ((a,b),(c,d))
def mul(A,B): return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B)) for row in A)
def scale(A,c): return tuple(tuple(c*a for a in row) for row in A)
def plus(A,B): return tuple(tuple(a+b for a,b in zip(l,r)) for l,r in zip(A,B))
def trans(A): return tuple(zip(*A))
def tr(A): return sum(A[i][i] for i in range(len(A)))
def norm(A): return sqrt(sum(x*x for row in A for x in row))
def inv(A):
    (a,b),(c,d)=A
    return scale(mat(d,-b,-c,a),1/(a*d-b*c))
def pow6(A): return mul(mul(mul(A,A),mul(A,A)),mul(A,A))
a=atanh(3**(-.25))
A=mat(cosh(a)+sinh(a),0,0,cosh(a)-sinh(a))
B=mat(cosh(a),sinh(a),sinh(a),cosh(a))
AB=mul(A,B)
N=mul(trans(AB),AB)
C=scale(inv(plus(N,I(2))),sqrt(tr(N)+2))
assert norm(plus(pow6(mul(AB,C)),I(2)))<1e-10
print('six rotations from SPD factors give -I in the plane')
def rounded(A,h):
    a=acosh(tr(A)/2)
    step=log(1+h)
    a2=round(a/step)*step
    return plus(scale(I(2),cosh(a2)),scale(plus(A,scale(I(2),-cosh(a))),sinh(a2)/sinh(a)))
for h in (.03,.01,.003,.001):
    R=pow6(mul(mul(rounded(A,h),rounded(B,h)),rounded(C,h)))
    assert norm(plus(R,I(2)))<24*h
    print(f'h={h:g}: even alternating blocks approximate -I to within 24h')
for n,D,expected in ((2,((-1,0),(0,-1)),-1),(3,((-1,0,0),(0,-1,0),(0,0,1)),-1/3)):
    H=scale(I(n),0); count=0
    for p in permutations(range(n)):
        for s in product((-1,1),repeat=n):
            Q=tuple(tuple(s[i]*(j==p[i]) for j in range(n)) for i in range(n))
            H=plus(H,mul(mul(Q,D),trans(Q))); count+=1
    assert norm(plus(scale(H,1/count),scale(I(n),-expected)))<1e-12
    print(f'd={n}: all {count} signed permutations give a negative scalar average')
