from fractions import Fraction as F
from itertools import product
E=[(1,0,0),(0,1,0),(0,0,1)]
S=E+[(1,1,0),(1,0,1),(0,1,1)]
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def rank(a):
    a=[list(map(F,r)) for r in a];m=0
    for j in range(len(a[0])):
        i=next((i for i in range(m,len(a)) if a[i][j]),None)
        if i is None:continue
        a[m],a[i]=a[i],a[m]
        a[m]=[x/a[m][j] for x in a[m]]
        for i in range(m+1,len(a)):
            c=a[i][j]
            if c:a[i]=[x-c*y for x,y in zip(a[i],a[m])]
        m+=1
    return m
def mono(a,k):
    return k[0]**a[0]*k[1]**a[1]*k[2]**a[2]
charge=S+[(1,-1,0),(1,0,-1),(0,1,-1),(1,1,1)]
ex=[a for a in product(range(4),repeat=3) if sum(a)==3]
assert rank([[mono(a,k) for a in ex] for k in charge])==10
basis=[(l,i,j) for l,i,j in product(range(3),repeat=3) if (i,j)!=(2,2)]
def mat(K,shear,long=()):
    rows=[]
    for k in K:
        j=next(i for i,x in enumerate(k) if x)
        perp=[cross(k,E[i]) for i in range(3) if i!=j]
        inputs=(perp if shear else E)+([k] if k in long else [])
        for u,w in product(inputs,perp):
            rows.append([u[l]*k[jj]*dot(w,cross(k,E[i])) for l,i,jj in basis])
    return rows
assert rank(mat(E+[(1,1,1)],False))==24
assert rank(mat(S,True))==21
assert rank(mat(S,True,E[:1]))==23
assert rank(mat(S,True,E[:2]))==24
print('exact cubic-charge, unrestricted-transverse, shear and supplementary ranks: PASS')
