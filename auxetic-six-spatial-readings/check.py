from fractions import Fraction as F
V=[(1,0,0),(0,1,0),(1,0,1),(-2,3,2),(1,2,-2),(0,1,1)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
for i in range(6):assert dot(V[i],V[(i+1)%6])==0
N=[[[F(n[i]*n[j],dot(n,n)) for j in range(3)] for i in range(3)] for n in V]
w=[F(j,32) for j in (15,5,20,17,27,12)]
for i in range(3):
    for j in range(3):assert sum(w[k]*N[k][i][j] for k in range(6))==(i==j)
A=[[n[0][0]-n[2][2],n[1][1]-n[2][2],2*n[0][1],2*n[0][2],2*n[1][2]] for n in N]
D=[[a-b for a,b in zip(A[i],A[(i+1)%6])] for i in range(6)]
G=[[2,1,0,0,0],[1,2,0,0,0],[0,0,2,0,0],[0,0,0,2,0],[0,0,0,0,2]]
H=[[sum(d[i]*d[j] for d in D)-F(G[i][j],10) for j in range(5)] for i in range(5)]
def det(B):
    if len(B)==1:return B[0][0]
    return sum((-1)**j*B[0][j]*det([row[:j]+row[j+1:] for row in B[1:]]) for j in range(len(B)))
minors=[det([row[:i] for row in H[:i]]) for i in range(1,6)]
assert all(q>0 for q in minors)
assert F(3,2)<F(59,48)**2 # 4/3+16sqrt(3/2)<21
assert 21**2*300 <365**2
assert F(1,9)-F(2,3)*365/5000>=F(1,18)
assert 18*F(3,2)*(F(365,3)+F(160,3))<4800
print("frame leading minors",*(str(q) for q in minors))
print("3D ordered cycle and explicit constants verified")
