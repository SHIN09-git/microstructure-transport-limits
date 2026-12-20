from itertools import product
checked=0
for J in range(4):
 for n0 in product(range(-2,3),repeat=J+1):
  for tail in range(4):
   n=n0+(tail,)
   S=[sum(n[k:]) for k in range(J+2)]
   brute=[]
   Bcap=tail+sum(max(a,0) for a in n0)
   for xs in product(range(Bcap+1),repeat=J):
      B=xs+(tail,)
      T=tuple(n[j]-(B[j-1] if j else 0)+B[j] for j in range(J+1))
      if min(T)>=0:brute.append(B)
   feasible=min(S)>=0
   assert bool(brute)==feasible,(n,S,brute)
   if feasible:
      M=tuple(S[1:])
      v=0; m=[]
      for j in range(J):
         v=max(0,v-n[j]);m.append(v)
      m=tuple(m+[tail])
      assert M in brute and m in brute
      assert M==tuple(max(B[j] for B in brute) for j in range(J+1))
      assert m==tuple(min(B[j] for B in brute) for j in range(J+1))
   checked+=1
print("Scale chains checked against exhaustive decompositions:",checked)
print("Exact feasibility, sharp componentwise extrema and total endpoints: PASS")
