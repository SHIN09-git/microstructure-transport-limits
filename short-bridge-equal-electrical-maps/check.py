from fractions import Fraction as Q
h,g,ell,r=Q(1),Q(1,2),Q(3,4),Q(1)
assert 2*r-2*ell-g==0 and r+g-2*ell==0
error=min((r-g)/2,ell/2)
assert error==Q(1,4)
lame=mu=beta=Q(1)
E=mu*(3*lame+2*mu)/(lame+mu)
electric=1/(2+1/beta)
elastic=1/(2/(lame+2*mu)+1/(beta*E))
assert (electric,elastic)==(Q(1,3),Q(15,16))
print("fixed interface coefficient, bounded area, scalar norm exponent",error)
print("uniform mode: scalar",electric,"straight elastic",elastic,"bent elastic",0)
