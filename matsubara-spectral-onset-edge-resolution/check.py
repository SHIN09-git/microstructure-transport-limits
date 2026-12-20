from math import pi,cos,log
for J in (8,16,32):
   a=[(i+.5)*pi/J for i in range(J)]
   b=[i*pi/J for i in range(J+1)]
   for m in range(1,2*J):
       x=sum(cos(m*t) for t in a)/J
       y=(cos(m*b[0])/2+sum(cos(m*t) for t in b[1:-1])+cos(m*b[-1])/2)/J
       assert abs(x)<1e-12 and abs(y)<1e-12
   mid=(1-cos(a[0]))/2
   grid=(1-cos(b[1]))/2
   assert .60 < mid*J*J < .63 and 1.82 < (grid-mid)*J*J < 1.86
print('midpoint and trapezoid cosine quadratures: exact-order moment rules replayed to 1e-12')
print('edge displacement scales J^-2 both with and without the zero gridpoint')
