from fractions import Fraction as F
def inv_apply(M, x):
    n=len(x); A=[[F(a) for a in row]+[F(y)] for row,y in zip(M,x)]
    for k in range(n):
        q=A[k][k]; A[k]=[v/q for v in A[k]]
        for i in range(n):
            if i==k: continue
            q=A[i][k]; A[i]=[v-q*w for v,w in zip(A[i],A[k])]
    return [r[-1] for r in A]
def dot(b,x): return sum(a*y for a,y in zip(b,x))
A=[[3,-1,0],[-1,3,-1],[0,-1,3]]
f=(0,1,0); g=(1,0,0)
L=dot(g,inv_apply(A,f)); m=dot(g,inv_apply(A,g))
Y=dot(f,inv_apply(A,f))
obs=[]
for gamma in (F(1),F(3)):
    Ag=[[x+gamma*g[i]*g[j] for j,x in enumerate(row)] for i,row in enumerate(A)]
    d=Y-dot(f,inv_apply(Ag,f))
    assert d==gamma*L**2/(1+gamma*m)
    obs.append((1/gamma,1/d))
slope=(obs[1][1]-obs[0][1])/(obs[1][0]-obs[0][0])
inter=obs[0][1]-slope*obs[0][0]
assert (1/slope,inter/slope)==(L**2,m)
print("two calibrated chemical shunts exactly recover analytic cross square and self response")
