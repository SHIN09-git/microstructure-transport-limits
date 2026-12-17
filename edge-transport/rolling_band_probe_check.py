from fractions import Fraction as F
rho,b0,L,h,H,eps=map(F,[".05",".002",".09",".0005","0",".000001"])
c=1-b0/rho
M=1/(rho*c**3)
D=min(b0,H+eps+M*h*h/2)
a=D/L
G2=min(1/c**2-1,4*M*D)
trace=1-a+(1+G2)/(1-a)
lam=F("1.02")
assert 0<a<1 and 2<trace<lam+1/lam
assert 2**10*eps<b0<=2**11*eps
print("Hessian upper",float(M),"height upper",float(D),"slope squared upper",float(G2))
print("exact energy factor < 1.02, trace upper",float(trace),"width factor <",float(lam*lam))
print("noiseless label bisections per ray",11)
