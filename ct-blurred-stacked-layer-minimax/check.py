from itertools import product

N=12
# Exact Q(zeta_12) embedding, zeta^4-zeta^2+1=0.
def zeta(j):
    p=[0]*max(5,j+1)
    p[j]=1
    for i in range(len(p)-1,3,-1):
        p[i-2]+=p[i];p[i-4]-=p[i];p[i]=0
    return tuple(p[:4])
rots=[[zeta((m*j)%N) for j in range(N)] for m in range(N)]
def read(x,h):
    return (sum(x),*[tuple(sum(x[j]*rots[m][j][q] for j in range(N)) for q in range(4)) for m in range(1,h+1)])
def runs(x):return sum(x[j]>x[j-1] for j in range(len(x)))
allx=list(product((0,1),repeat=N))
for h in range(1,7):
    pics=[x for x in allx if runs(x)<=h]
    assert len({read(x,h) for x in pics})==len(pics)
    print(h,'maximal phase-a interval count: exact discrete moment uniqueness',len(pics))
for p in (1,2,3,4,6):
    repeat=N//p
    x=tuple(int(i%repeat==0) for i in range(N));y=x[1:]+x[:1]
    assert x!=y and runs(x)==runs(y)==p
    assert read(x,p-1)==read(y,p-1) and read(x,p)!=read(y,p)
print('highest contiguous vertical harmonic needed in',5,'exact periodic examples')
print('PASS')
