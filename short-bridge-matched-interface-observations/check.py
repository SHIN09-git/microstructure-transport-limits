from fractions import Fraction as Q
c,I,mu=Q(51,50),Q(149,150),Q(47,100)
assert c>I and c*I**2>1
b=I-(1-2*mu)*c
assert b>0 and c*b*b>(2*mu)**2
upper_area=Q(31,1000)
assert c**3<(1+upper_area)**2
assert upper_area**2/(c*c-1)<Q(4,100)
h,g,ell,r=Q(1),Q(1,2),Q(3,4),Q(1)
assert 2*r-2*ell-g==0
assert g-2*ell==-1 and g/2==Q(1,4)
print("strict prototype: normal fraction < 47/100; blind length/g < 4/100")
print("bounded spring coefficient and passive blind shielding zeta/h")
