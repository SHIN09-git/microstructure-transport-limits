from fractions import Fraction as F
def add(x,y): return x[0]+y[0],x[1]+y[1]
def mul(x,y): return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def conj(x): return x[0],-x[1]
def sub(x,y): return add(x,mul((-1,0),y))
def div(x,y):
    d=y[0]**2+y[1]**2
    a,b=mul(x,conj(y))
    return F(a,d),F(b,d)
def law(a,w): return div((1,w),(a-w*w,w))
def det(fun,w1,w2):
    z1,z2=fun(w1),fun(w2)
    k=(-z1[1]/w1,-z2[1]/w2)
    j=div(sub(z1,conj(z2)),(0,-w1-w2))
    return k[0]*k[1]-mul(j,conj(j))[0]
assert det(lambda w:law(F(1,16),w),1,2)<0
assert det(lambda w:law(F(1,2),w),1,2)<0
def mix(w): return mul((F(1,4),0),add(add(law(0,w),mul((2,0),law(1,w))),law(4,w)))
assert det(mix,20,40)<0
print("exact two-frequency determinant negative: overdamped, supercritical and mixed")
