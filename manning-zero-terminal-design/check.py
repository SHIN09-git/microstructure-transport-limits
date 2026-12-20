from fractions import Fraction as F
g=(F(1),-F(1,100),-F(1))
q=(F(1),F(20096,130977),-F(6137,130977))
Q=sum(q);k=F(40,183);z=F(1,20)
r=q[0]/sum(q[:2]);T=sum(q[:2])/Q
s=1/(1+r*g[0]+(1-r)*g[1])
c=(r*s,(1-r)*s,1-s)
e=(r,1-r,F(-1))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
assert 0<s<1<T and dot(c,g)==0 and Q>0
assert tuple(Q*((T-s)*u+v) for u,v in zip(e,c))==q
assert (T-s)/(1-s)>1 and -(T-s)/s<1
assert q[0]>0 and q[1]>0>q[2] and g[1]<0
a=[h/(u+z) for h,u in zip(q,g)]
assert min(a)>0 and z*sum(a)==k*Q
assert sum(h*u/(u+z)**2 for h,u in zip(q,g))==0
assert -2*sum(h*u/(u+z)**3 for h,u in zip(q,g))==F(8152000,175959)>0
j=[[-z*h/(u+z)**2 for u,h in zip(g,q)],[h*(z-u)/(u+z)**3 for u,h in zip(g,q)],c]
def det(j):
 a,b,c=j
 return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
assert det(j)==-F(1409002277600000,273386237201847)
print("pure-to-binary terminal geometry, moment margins, positive fold and nonzero thermodynamic Jacobian")
print("PASS")
