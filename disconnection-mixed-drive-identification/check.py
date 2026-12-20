from fractions import Fraction as Q
a=[1,-2,1]
w={(i,j):a[i-1]*a[j-1] for i in (1,2,3) for j in (1,2,3)}
for i in (1,2,3):
    assert sum(w[i,j] for j in (1,2,3))==sum(j*w[i,j] for j in (1,2,3))==0
    assert sum(w[j,i] for j in (1,2,3))==sum(j*w[j,i] for j in (1,2,3))==0
for b in (0,1):
    mixed=sum(w[i,j]*(i,j)[b]*(Q(2**i*3**j)-Q(1,2**i*3**j))/2 for i,j in w)
    assert mixed!=0
for B in (1,4,12):
    v={(2*B+1)*i+j for i in range(-B,B+1) for j in range(-B,B+1)}
    assert len(v)==(2*B+1)**2
    assert all((2*B+1)*i+j!=0 for i in range(-B,B+1) for j in range(-B,B+1) if i or j)
print('exact pure-drive alias, mixed response and projection library separation: PASS')
