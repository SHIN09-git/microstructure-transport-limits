from fractions import Fraction as F
q,d=5,3
for sigma in [F(1),F(1,8),F(1,128),F(1,8192)]:
    # Diagonal SVD coordinates, mixed generic v respecting |v_i| ≤ sigma.
    s=[sigma,F(1),F(1),F(1),F(1)]
    C=[sigma*sigma/t**2 for t in s]
    v=[sigma*F(i+1,5) for i in range(q)]
    b=[-d*x/t for x,t in zip(v,s)]
    schur=sum(x*x/y for x,y in zip(b,C))
    assert schur==d*d*sum(x*x for x in v)/(sigma*sigma)<=d*d*q
    assert max(C)==1 and all(t*x+d*y==0 for t,x,y in zip(s,b,v))
    print(sigma,schur)
assert (F(25,2)-8)**2>4*q # eta_3 > 1/75
print('uniform d=3 gap exceeds 1/75')
