from math import cosh,sinh,sqrt

def mul(A,B):
    return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B)) for row in A)
def transfer(a,q):
    c=cosh(q); s=sinh(q)
    return ((c,s/a),(a*s,c))
def compute(segs,eps):
    M=((1.,0.),(0.,1.))
    for a,l in segs:
        M=mul(transfer(a,eps*l),M)
    tr=M[0][0]+M[1][1]
    delta=sqrt((tr-2)*(tr+2)); p=M[0][1]
    A=(.5*(tr+delta)-M[0][0])/p
    B=(M[0][0]-.5*(tr-delta))/p
    assert A>0 and B>0
    E=delta/(2*p)
    assert abs(E-(A+B)/2)<1e-10
    return tr,E

sequences=[
    ((1.,.5),(4.,.5)),
    ((1.,.25),(4.,.5),(1.,.25)),
    ((4.,.25),(1.,.5),(4.,.25)),
]
tr0,E0=compute(sequences[0],1.)
tr1,E1=compute(sequences[1],1.)
tr2,E2=compute(sequences[2],1.)
assert abs(tr0-tr1)<1e-12 and abs(tr0-tr2)<1e-12
assert E1<E0<E2
print('same Floquet trace, different positions, both half-line energies agree')
prev=None
for N in (8,16,32,64,128):
    err=max(abs(compute(segs,1/(.7*N))[1]-2) for segs in sequences)
    assert .01<N*N*err<1
    if prev:
        assert 3.8<prev/err<4.2
    prev=err
    print(f'N={N}: nonconstant layering signal approaches 2 on the N^(-2) scale')
