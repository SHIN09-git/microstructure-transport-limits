from fractions import Fraction as F
from pathlib import Path
from sys import argv
WITNESSES={"25":[["2.20572e+01","4.46684e+01","2.88696e+03","4.01513e+01"],["2.20408e+01","5.62341e+01","2.89125e+03","5.32078e+01"]],"75":[["7.25978e+01","9.99999e-02","9.20423e+02","3.08586e+02"],["7.24388e+01","1.25890e-01","1.02136e+03","2.94826e+02"]],"80":[["7.78667e+01","9.99999e-02","1.84871e+02","1.64177e+02"],["7.75829e+01","1.77820e-01","3.27952e+02","2.28914e+02"]],"85":[["8.31644e+01","9.99999e-02","4.15175e+01","2.90715e+01"],["8.28610e+01","1.77820e-01","5.99035e+01","5.62249e+01"]],"100":[["9.84584e+01","7.07946e+01","5.01015e+01","5.17889e+01"],["9.84574e+01","7.94328e+01","5.85066e+01","6.11617e+01"]],"105":[["1.03508e+02","3.54813e+01","3.84803e+01","1.46233e+01"],["1.03491e+02","7.07946e+01","2.65376e+01","1.99776e+01"]]}
specs=[('25',53,55,'0.022','modulus'),('75',0,2,'0.015','modulus'),('80',0,5,'0.059','modulus'),('85',0,5,'0.061','modulus'),('100',57,58,'0.037','modulus'),('105',51,57,'0.183','monotonicity')]
for T,i,j,eps,kind in specs:
 raw=WITNESSES[T]
 if len(argv)>1 and argv[1]!='-':
  lines=(Path(argv[1])/'new_method'/'Data'/('T'+T+'.txt')).read_text().splitlines()
  entries=[lines[2+k].split() for k in [i,j]]
  assert [int(y[0]) for y in entries]==[i,j]
  assert [[y[k] for k in (1,3,10,11)] for y in entries]==raw
 (_,f,s,l),(_,g,t,m)=[list(map(F,row)) for row in raw]
 e=F(eps)
 assert 0<f<g and min(s,t,l,m)>0
 if kind=='modulus':
  P=max(0,abs(t-s)-e*(t+s));Q=max(0,abs(m-l)-e*(m+l))
  bound=(g-f)**2/(f*g)*l*m*(1+e)**2
  assert P*P+Q*Q>bound
 else:assert s*(1-e)>t*(1+e)
 print('setpoint',T,'rows',i,j,'infeasible box',eps,'test',kind)
print('PASS')
