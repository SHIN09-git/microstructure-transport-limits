import sympy as S, functools
p,h=S.symbols('p h')
def P(x):return S.Poly(x,p,h,domain=S.ZZ)
z=P(h+3); Z=4*z; U=z*z+3; V=2*(z*z-3); pp=P(p); K=(pp*Z)**2+U**2-Z**2;W=2*pp*Z**2
d={}
def add(D,N):
 if D in d:d[D]+=N
 else:d[D]=N
def terms(a,b,M,N,scale):
 Ad=(a*a*K*K+W*W)*(b*b*K*K+W*W)
 ar=-(a*b*K*K-W*W); ai=(a+b)*K*W
 B=Z**2-(U**2-Z**2)*a*b
 def f(r,j,D):add(Ad*D,scale*(ar*r-ai*j))
 f(Z**2*(1-pp*pp*a*b)+B,-pp*(a+b)*Z**2,2*Z**2)
 def cross(a,b,M):
  R=-Z*M-B; I=pp*a*Z*M
  D=Z+M; E=pp*b*Z
  f(R*D+I*E,I*D-R*E,Z*(D*D+E*E))
 cross(a,b,N);cross(b,a,M)
 R=M*N+B; D=M+N; E=pp*(a+b)*Z
 f(R*D,-R*E,Z*(D*D+E*E))
terms(1,1,U,U,1);terms(1,-2,U,V,2)
print('Distinct positive denominator groups:',len(d))
N=P(0)
for den,num in d.items():
 N+=num*functools.reduce(lambda a,b:a*b,[D for D in d if D!=den],P(1))
c=N.coeffs()
print('Common numerator: terms',len(c),'negative',sum(1 for x in c if x<0),'dims',N.degree_list())
print('Common numerator at arbitrary p>0,h=0 positive:',all(x>0 for x in N.eval(h,0).coeffs()))
assert all(x>0 for x in c)
assert not N.eval(h,0).is_zero
D=functools.reduce(lambda a,b:a*b,d,P(1))
p1=S.Poly(p,p,domain=S.ZZ)
lhs=2*12**4*N.eval(h,0)*(p1*p1+1)*(p1*p1+4)**2
rhs=3*D.eval(h,0)*(p1*p1-p1+2)*(p1*p1+p1+2)
assert lhs==rhs
print('Exact parallel-limit coefficient identity: PASS')
print('All-angle all-length cubic separation: PASS')
