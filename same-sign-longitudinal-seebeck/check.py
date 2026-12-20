from fractions import Fraction as Q

def matrix(a,b,c,d): return ((Q(a),Q(b)),(Q(c),Q(d)))
def add(a,b): return tuple(tuple(a[i][j]+b[i][j] for j in range(2)) for i in range(2))
def sc(a,c): return tuple(tuple(c*x for x in row) for row in a)
def sub(a,b): return add(a,sc(b,-1))
def trans(a): return tuple(zip(*a))
def mul(a,b): return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)) for i in range(2))
def inv(a):
    (x,y),(z,w)=a
    d=x*w-y*z
    assert d>0
    return sc(matrix(w,-y,-z,x),1/d)
def avg(a,b,w): return add(sc(a,w),sc(b,1-w))
def law(k,s): return matrix(1,s,s,k+s*s)
def inner(low,high,n,f):
    x,y=n
    assert x*x+y*y==1
    H=inv(avg(inv(high),inv(low),f))
    T=avg(high,low,f)
    D=sub(H,T)
    return add(T,sc(D,x*x)),sc(D,x*y),add(T,sc(D,y*y))
def xprec(first,second,w):
    A,B,C=first; D,E,F=second
    J,K=inv(C),inv(F)
    H=inv(avg(J,K,w))
    Y=avg(mul(B,J),mul(E,K),w)
    return add(avg(sub(A,mul(mul(B,J),trans(B))),sub(D,mul(mul(E,K),trans(E))),w),mul(mul(Y,H),trans(Y)))
def ratio(k1,k2,n1,n2,f1,f2,w,shift):
    low=law(1,shift)
    A=xprec(inner(low,law(k1,1+shift),n1,f1),inner(low,law(k2,shift),n2,f2),w)
    assert A[0][0]>0
    return A[0][1]/A[0][0]

data=[
    (4,1000,(Q(3,5),Q(4,5)),(Q(-9,41),Q(40,41)),Q(1,2),Q(1,2),Q(1,2),Q(1,20),Q(-2542145750,28359716017),Q(-39,1000)),
    (9,20,(Q(4,5),Q(3,5)),(Q(-3,5),Q(4,5)),Q(1,4),Q(3,4),Q(1,10),Q(1,250),Q(-137714867,15894437752),Q(-46,10000)),
    (10,10,(Q(45,53),Q(28,53)),(Q(-20,29),Q(21,29)),Q(1,4),Q(3,4),Q(1,20),Q(1,4000),Q(-2089430587722628,4137394942221671035),Q(-25,100000)),
]
for *geom,c,target,bound in data:
    assert min(c,1+c)>0
    assert ratio(*geom,Q(0))==target
    assert ratio(*geom,c)==target+c < bound
    print(f'thermal contrast {max(geom[:2])}: exact unshifted {target}, shifted below {bound}')
