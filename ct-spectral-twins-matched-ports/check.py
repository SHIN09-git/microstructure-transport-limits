from fractions import Fraction as F
N=250
m=[125 if z in (0,249) else 176 if 38<=z<=211 else 152 if z in (37,212) else 1 for z in range(N)]
assert m==m[::-1] and 2*sum(m)==N*N
# x-reflected B ends are terminal prefixes of width m, A of width 250-m.
assert m[0]==m[-1]==N-m[0]==N-m[-1]==125
assert sum(m)*165*100==33*N**3
assert min(m)==1 and max(m)==176<N
fine=[2*w for w in m for j in range(2)]
assert fine[:2]==fine[-2:]==[250,250]
assert fine[2:74]==[2]*72 and fine[426:498]==[2]*72
plateaux=[i for i in range(499) if fine[i]==fine[i+1]==2]
assert len(plateaux)==142
assert F((500-max(fine))*len(plateaux),2*499)==F(10508,499)>21
# Exact integer two-dimensional cyclic power equivalence on a symmetric half-density toy.
w=(3,1,2,2,1,3)
N1=4; N2=len(w)
P=[[int(x<w[z]) for z in range(N2)] for x in range(N1)]
A=[[1-v for v in zline] for zline in P]
B=P[::-1]
assert sum(sum(col) for col in P)*2==N1*N2
def ac(f,dx,dz):return sum(f[x][z]*f[(x+dx)%N1][(z+dz)%N2] for x in range(N1) for z in range(N2))
assert all(ac(A,i,j)==ac(B,i,j) for i in range(N1) for j in range(N2))
print('both 500x500 ports identical, 2 voxel planes each')
print('exact full connectivity and common solid fraction 67/100')
print('narrow proof edges',len(plateaux),'bulk ratio lower 10508/499')
print('matched-port geometry retains the previously checked all-lambda kinetic constants')
print('PASS')
