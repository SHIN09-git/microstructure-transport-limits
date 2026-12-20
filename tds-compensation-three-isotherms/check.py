from fractions import Fraction as F
a,b=F(7,3),F(0);a1,b1=F(5),-F(16,3)
E=[F(17,10),F(23,10)];E1=[F(19,10),F(21,10)]
def law(a,b,E,t):return sorted(b+(a-t)*e for e in E)
for t in (F(3),F(1)):assert law(a,b,E,t)==law(a1,b1,E1,t)
assert law(a,b,E,F(2))!=law(a1,b1,E1,F(2))
beta=[F(1),F(2),F(3)]
def cum(L):
 m=sum(L)/2
 return m,sum((v-m)**2 for v in L)/2
m,v=zip(*(cum(law(a,b,E,t)) for t in beta))
A=(v[0]-2*v[1]+v[2])/2
B=v[1]-v[0]-3*A
mu=m[0]-m[1]
ar=-B/(2*A);br=m[0]-(ar-1)*mu
assert A==F(9,100) and ar==a and br==b and mu==2
print("two exact indistinguishable compensation graphs; three-temperature moment recovery")
print("PASS")
