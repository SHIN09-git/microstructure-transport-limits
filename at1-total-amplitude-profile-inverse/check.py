from fractions import Fraction as Q
n=0
for a in (Q(1,3),Q(1),Q(7,3)):
 for lam in (Q(1,5),Q(1),Q(5,2)):
  for sH in (Q(1,5),Q(1),Q(4,3)):
   L=2*lam*sH
   assert a*L/(2*lam)==a*sH
   assert lam/(L/a)==a/(2*sH)
   assert 2*(a*sH)*(a/(2*sH))==a*a
   n+=1
print("Homogeneous flux and amplitude derivative:",n)
n=0
for a in (Q(1,3),Q(1),Q(5,3)):
 for ap in (Q(-5,4),Q(0),Q(7,8)):
  for lam in (Q(1,3),Q(1),Q(8,5)):
   for zL,zR in ((Q(1),Q(1)),(Q(1),Q(2)),(Q(2),Q(1))):
    for zLH,zRH in ((Q(1,2),Q(3,2)),(Q(1),Q(1))):
     w,d=zL+zR,zL-zR
     wH,dH=zLH+zRH,zLH-zRH
     zLs=a/(2*lam)-zL*zLH/(lam*a)
     zRs=-a/(2*lam)+zR*zRH/(lam*a)
     ds=zLs-zRs
     g=d/(lam*a); gH=dH/(lam*a); gs=(ds-lam*ap*g)/(lam*a)
     b=lam**2*g/2; K=lam**2*(gs+g*gH/2)-1
     assert b*(2*a*ap)+K*(a*a)==-w*wH/2
     n+=1
print("Positive local flux eliminations:",n)
print("PASS")
