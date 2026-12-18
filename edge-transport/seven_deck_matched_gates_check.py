"""Verify private-role truth/marginals and axial row transitions."""
from collections import Counter
from itertools import product
from fractions import Fraction as F
p=(3,3,3,5)
targets=[s for s in product((1,-1),repeat=4) if s[0]*s[1]*s[2]*s[3]==1]
assert len(targets)*3*3*3*5==1080
margs=[]
for c in (0,1):
  rows=Counter()
  selected={}
  count=Counter()
  independence=Counter()
  for i,j,k in product(range(30),range(6),range(6)):
    t=(i%3,j%3,k%3,i%5)
    s=((-1)**i,(-1)**j,(-1)**k,(-1)**(i+j+k+c))
    independence[s[:3],t]+=1
    for a in targets:
      for l in product(*(range(r) for r in p)):
        sequence=[]
        for role,mod in enumerate(p):
          detector=t[role]==l[role]
          carrier=(s[role]==a[role] and t[role]==l[role]) or (
              s[role]!=a[role] and t[role]==(l[role]+1)%mod)
          count[(a,l,role,0)]+=detector
          count[(a,l,role,1)]+=carrier
          sequence.extend((detector,carrier))
        yes=all(sequence)
        rows[i,j,k]+=yes
        if yes:
          selected[i,j,k]=(a,l)
  assert set(rows.values())=={1-c}
  assert set(independence.values())=={1}
  margs.append(count)
  print("sample",c,"macro-cells",len(rows),"selected branches",len(selected))
  if c==0:
    path=[selected[0,0,k] for k in range(6)]
    for k,(a,l) in enumerate(path):
      assert l[:3]==(0,0,k%3) and a[2]==(-1)**k
    print("target sequence in one 6-cell axial cycle",[p[0] for p in path])
assert margs[0]==margs[1]
assert all(sum(F((i==j)-(i==(j+1)%m),2) for i in range(m))==0
    for m in (3,5) for j in range(m))
print("gate marginals and private mean-zero coefficients match")
