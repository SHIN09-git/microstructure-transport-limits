from fractions import Fraction as F
for s in (F(1,100),F(1,10),F(1,3),F(1,2),F(3,4),F(99,100)):
 r=s*s;d=(1-r)/(1+r);q=2*s/(1+r)
 assert 1-d*d==q*q
 ab=(1-q)/(2*d*d)
 den=(1-d*d*ab)**2-d*d/4
 num=F(1,2)*(1+d*d*ab)
 th=q*q*num/den
 assert th==q*(3-q)/(2*(1+q))
 assert 0<th<F(1,2)
 if r==F(1,4):assert th==F(22,45) and 1-th==F(23,45)
print("exact folded-interval activation bounds at six anchors; [22/45, 23/45] at contrast 1/4")
print("PASS")
