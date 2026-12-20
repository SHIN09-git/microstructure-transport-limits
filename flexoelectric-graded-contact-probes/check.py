from fractions import Fraction as F
for j in range(-9,10):
 for k in range(-9,10):
    cj=F(1-j*j,1+j*j);sj=F(2*j,1+j*j)
    ck=F(1-k*k,1+k*k);sk=F(2*k,1+k*k)
    a=F(2); cz,sz,cx,sx=cj,sj,ck,sk
    sin_d=sz*cx-cz*sx; cos_d=cz*cx+sz*sx
    v=(cz,sz,a*sx); w=(-sz,cz,a*cx)
    n=(v[1]*w[2]-v[2]*w[1],v[2]*w[0]-v[0]*w[2],v[0]*w[1]-v[1]*w[0])
    assert n==(a*sin_d,-a*cos_d,1)
    assert sum(x*y for x,y in zip(n,(sin_d,-cos_d,sin_d)))==a+sin_d>0
    assert sum(x*y for x,y in zip(n,(a*sin_d,-a*cos_d,a*sin_d)))==a*a+a*sin_d>0
print('exact graded-flexoelectric frame and step-two bracket determinants: PASS')
