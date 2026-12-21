from itertools import product
from fractions import Fraction as F
pos=((0,0),(1,1),(2,2),(1,2),(0,2),(0,1))
x=(1,0,0)
D=lambda i,j:int(i==j)
def dG(i,j,m,k,t):
 return t*D(i,j)*(3*x[m]*x[k]-D(m,k))+D(i,k)*D(j,m)+D(j,k)*D(i,m)-3*((D(i,k)*x[j]+x[i]*D(j,k))*x[m]+(D(i,m)*x[j]+x[i]*D(j,m))*x[k]+x[i]*x[j]*D(m,k))+15*x[i]*x[j]*x[m]*x[k]
def H(t):
 def g(i,m,j,k):return F(dG(i,j,m,k,t)+dG(m,j,i,k,t),2)
 return [[g(i,m,j,k)+(g(i,m,k,j) if j!=k else 0) for j,k in pos] for i,m in pos]
for t in (2,3,4,6):
 exp=[[2*t+2,-2,-2,0,0,0],[-2,2-t,1,0,0,0],[-2,1,2-t,0,0,0],[0,0,0,1-t,0,0],[0,0,0,0,F(t-7,2),0],[0,0,0,0,0,F(t-7,2)]]
 assert H(t)==exp
 assert (2*t+2)*(3-t)-8==-2*(t-1)**2
print('exact symmetrized Kelvin-axis Hessian and normal block determinant')
print('invertible at every stable 1<tau<7 by the displayed affine factors')
print('PASS')
