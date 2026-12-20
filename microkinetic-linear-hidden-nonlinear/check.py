from fractions import Fraction as F
K=F(1,1024)
w=[1,-1,0,0,0,0]
h=[0,0,0,0,1,1]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def model(u):
    Z=1+u+u*u
    p=[F(1)/Z,u/Z,u*u/Z]
    pd=[-(1+2*u)/Z**2, (Z-u*(1+2*u))/Z**2, (2*u*Z-u*u*(1+2*u))/Z**2]
    pi=[p[i//2]/2 for i in range(6)]
    di=[pd[i//2]/2 for i in range(6)]
    ell=[u*u,-2*u,1]; L=[ell[i//2] for i in range(6)]
    g=[a*b for a,b in zip(pi,L)]
    H=[[K*(w[i]*g[j]+g[i]*w[j])/pi[j] for j in range(6)] for i in range(6)]
    for i in range(6):
        assert sum(H[j][i] for j in range(6))==0
        assert dot(H[i],pi)==dot(H[i],di)==0
        for j in range(6):
            assert H[i][j]*pi[j]==H[j][i]*pi[i]
            if i!=j:assert pi[i]+H[i][j]>0
    return pi,di,H,g
for u in [F(1),F(3,2),F(2)]:
    pi,di,H,g=model(u)
    assert dot(w,di)==0 and dot(h,di)>0
    old=model(F(1))[0]
    pulse=dot([x+y for x,y in zip(h,w)],[dot(row,old) for row in H])
    assert pulse==2*K*(1-u)**2/3
    print(u,"pulse derivative gap",pulse)
for z in [F(1,2),F(2),F(5)]:
    assert -1/(z+1)+F(1,2)+1/(2*(2*z+1))==z*z/((z+1)*(2*z+1))
print("detailed balance, shared linear response, and nonlinear pulse checked")
