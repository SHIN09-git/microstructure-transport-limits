from fractions import Fraction as F
g=[1,-2,1];q=[0,1,2]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
assert sum(g)==0 and dot(g,q)==0 and dot(g,[a*a for a in q])==2
for t in [F(2),F(3),F(7)]:
    Z=1+t+t*t; p=[1/Z,t/Z,t*t/Z]
    k=p[0]*p[1]/2
    H=[[k*g[i]*g[j]/p[j] for j in range(3)] for i in range(3)]
    G=[[p[i]-(i==j)+H[i][j] for j in range(3)] for i in range(3)]
    assert G[0][1]==G[1][0]==0
    assert G[2][0]>0 and G[0][2]>0 and G[1][2]>0 and G[2][1]>0
    for j in range(3):
        assert dot(q,[G[i][j] for i in range(3)])==dot(q,p)-q[j]
        assert sum(G[i][j] for i in range(3))==0
        for i in range(3):assert G[i][j]*p[j]==G[j][i]*p[i]
    gg=sum(F(g[i]**2)/p[i] for i in range(3))
    lam=k*gg
    assert 0<lam<1
    print("e^u",t,"hidden eigenvalue shift",lam,"fourth prefactor",4/gg)
print("exact detailed balance and electrically hidden edge verified")
