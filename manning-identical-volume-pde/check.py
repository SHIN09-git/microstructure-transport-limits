from fractions import Fraction as F
q=[F(1),F(66190,705551),-F(1919,14399)];g=[F(1),-F(1,100),-F(1)]
zs=[F(1,10),F(1,50)];la=F(40,143)
def trim(p):
 while len(p)>1 and p[-1]==0:p.pop()
 return p
def add(a,b):
 n=max(len(a),len(b));r=[F(0)]*n
 for i,v in enumerate(a):r[i]+=v
 for i,v in enumerate(b):r[i]+=v
 return trim(r)
def mul(a,b):
 r=[F(0)]*(len(a)+len(b)-1)
 for i,u in enumerate(a):
  for j,v in enumerate(b):r[i+j]+=u*v
 return trim(r)
def sc(a,w):return [w*v for v in a]
def sums(p):
 a=[F(0)]
 for x in p:a=add(a,x)
 return a
def rem(p,d):
 a=p[:]
 while len(a)>=len(d):
  b=[F(0)]*(len(a)-len(d))+sc(d,-a[-1]/d[-1])
  a=add(a,b)
 return a
def val(p,u):
 a=F(0)
 for b in reversed(p):a=a*u+b
 return a
def det(m):
 return sums(mul(m[0][i],add(mul(m[1][(i+1)%3],m[2][(i+2)%3]),sc(mul(m[1][(i+2)%3],m[2][(i+1)%3]),-1))) for i in range(3))
c=[[F(1,2),-F(99,200)],[F(0),F(1)],[F(1,2),-F(101,200)]]
zero=[F(0)]
V=[[c[2],zero,sc(c[0],-1)],[zero,c[2],sc(c[1],-1)]]
E=add(sums(sc(mul(x,x),(y+zs[0])*(y+zs[1])/qq) for x,y,qq in zip(c,g,q)),[-zs[0]*zs[1]/sum(q)])
lo=F(920,1000);hi=F(921,1000)
assert val(E,lo)<0<val(E,hi)
for m,z in enumerate(zs):
 a=[p/(v+z) for p,v in zip(q,g)];A=sum(a)
 cols=[]
 for k in range(3):
  L=[[F(i==j==k)+la*((int(i==k)*a[j]+a[i]*int(j==k))/A-a[i]*a[j]/(A*A)) for j in range(3)] for i in range(3)]
  def bil(u,v):return sums(sc(mul(u[i],v[j]),L[i][j]) for i in range(3) for j in range(3))
  cols.append([bil(V[0],V[0]),bil(V[0],V[1]),bil(V[1],V[1])])
 R=rem(det(list(zip(*cols))),E)
 assert len(R)==2
 sg=1 if m==0 else -1
 assert sg*val(R,lo)>0 and sg*val(R,hi)>0
 print("branch",m+1,"exact Jacobian sign",sg)
print("PASS")
