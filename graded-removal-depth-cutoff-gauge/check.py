from fractions import Fraction as F
la=F(1,10000); a=1+la; u=F(1,2)+la
end=(a/u)**2/4
mat=[[F(1,i+j+1) for j in range(4)] for i in range(3)]+[[F(1)]*4]
vals=[a,F(1,2),F(1,12)+1/(4*a),end]
aug=[x+[y] for x,y in zip(mat,vals)]
for j in range(4):
    p=next(i for i in range(j,4) if aug[i][j]); aug[p],aug[j]=aug[j],aug[p]
    s=aug[j][j]; aug[j]=[v/s for v in aug[j]]
    for i in range(4):
        if i!=j:
            s=aug[i][j]; aug[i]=[v-s*w for v,w in zip(aug[i],aug[j])]
b=[row[-1] for row in aug]
assert [sum(x*y for x,y in zip(row,b)) for row in mat]==vals
assert abs(b[0]-1)+sum(abs(x) for x in b[1:])<F(1,20)
assert end!=1
r=F(1,1000); amin=1-r; amax=1+r; umin=F(1,2)-r; umax=F(1,2)+r
e1=max(abs(4-a*a/(2*u**3)) for a in [amin,amax] for u in [umin,umax])
e2=max(abs(a/(2*u*u)-2) for a in [amin,amax] for u in [umin,umax])
assert e1+e2<F(1,20)
assert 2*F(13,2)*(e1+e2)<1 and 4*la*la<r*r
print("exact positive cutoff profile endpoint modulus:",end)
print("matching rigidity on [1/2,1] by normalized flow; distinct on the observed interval")
print("PASS")
