from fractions import Fraction as F
A=(F(3,2),F(5,2),F(2,9),F(4,9))
B=(F(2),F(4,3),F(3,4),F(1))
def observations(row):
    G,K,c,kappa=row
    M=K+4*G/3; S=c+1/M; beta=c/S
    return 2*G*(1-G/M),2*G*(1-G*beta/M),S/kappa
assert observations(A)==observations(B)==(2,F(5,2),1)
zd,zu,s_over_kappa=observations(A)
k=1; m=2; assert m*m-k*k==3*s_over_kappa
D=zu-(zu-zd)*F(2*k,m+k)
S=zu-(zu-zd)*F(2*k*k,m*(m+k))
assert D==F(13,6) and S==F(7,3)
lateral=[1-D/(2*row[0]) for row in [A,B]]
assert lateral==[F(5,18),F(11,24)]
print("both Z_d, Z_u, S/kappa:",zd,zu,s_over_kappa)
print("normal impedances (drained, sealed) at s=3 and k=1:",D,S)
print("distinct lateral/normal amplitudes, drained:",*lateral)
print("PASS")
