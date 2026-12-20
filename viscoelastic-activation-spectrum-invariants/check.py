from collections import Counter
from fractions import Fraction
A=(0,1,4,10,12,17); B=(0,1,8,11,13,17)
diff=lambda s:Counter(i-j for i in s for j in s)
assert diff(A)==diff(B) and tuple(sorted(17-i for i in A))!=B
s=lambda x,t:sum(t**i for i in x)
J=lambda x,t:Fraction(len(x)*s(x,t*t),s(x,t)**2)
assert J(A,2)!=J(B,2)
assert s(A,2)*s(A,Fraction(1,2))==s(B,2)*s(B,Fraction(1,2))
print('matched positive differences:', sorted(k for k in diff(A) if k>0))
print('J_A, J_B at exp(beta)=2:',J(A,2),J(B,2))
print('mean activation:',Fraction(sum(A),6),Fraction(sum(B),6))
print('PASS')
