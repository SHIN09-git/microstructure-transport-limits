import mpmath as m
m.mp.dps=65
sig=[m.mpf(2),m.mpf(3)]; c=[m.mpf(8),m.mpf(3)]
eps=L=m.mpf(1)
I=m.eye(2)
cv=m.matrix([c])
one=m.matrix([[1],[1]])
def adm(X,gi,geL,geR):
    K=m.diag([X**2*c[i]/sig[i] for i in range(2)]) + one*cv/eps
    detroot=m.sqrt(m.det(K))
    P=(K+detroot*I)/m.sqrt(K[0,0]+K[1,1]+2*detroot)
    U=m.expm(-L*P)
    C=(I+U*U)*(I-U*U)**-1
    S=2*U*(I-U*U)**-1
    M0=P**-1*C-P**-2/L
    M1=P**-2/L-P**-1*S
    A0=P*C+m.diag([m.mpf(gi)/sig[0],m.mpf(geL)/sig[1]])-one*cv*M0/eps
    A1=P*C+m.diag([m.mpf(1)/sig[0],m.mpf(geR)/sig[1]])-one*cv*M0/eps
    B=-P*S-one*cv*M1/eps
    C4=m.matrix(4,4)
    for i in range(2):
        for j in range(2):
            C4[i,j]=A0[i,j]; C4[i,j+2]=B[i,j]
            C4[i+2,j]=B[i,j]; C4[i+2,j+2]=A1[i,j]
    E=-1/L
    w=m.lu_solve(C4,m.matrix([E,E,-E,-E]))
    return sum(sig[j]*(w[j]-w[j+2]) for j in range(2))/L
def signed(X):
    return X**5*(adm(X,2,3,1)-adm(X,1,3,1)-adm(X,2,1,3)+adm(X,1,1,3))
a,b=signed(m.mpf(100)), signed(m.mpf(400))
target=-m.mpf(2)/3
assert abs(b-target)<abs(a-target)<m.mpf('0.05')
assert abs(b-target)<m.mpf('0.01')
print("full boundary solver converges to signed X^-5 coefficient -2/3")
