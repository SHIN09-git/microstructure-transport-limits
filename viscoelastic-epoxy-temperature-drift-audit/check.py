from fractions import Fraction as F
from pathlib import Path
from sys import argv
RAW={"80":[["7.78667e+01","9.99999e-02","1.84871e+02","1.64177e+02"],["7.75829e+01","1.77820e-01","3.27952e+02","2.28914e+02"]],"85":[["8.31644e+01","9.99999e-02","4.15175e+01","2.90715e+01"],["8.28610e+01","1.77820e-01","5.99035e+01","5.62249e+01"]],"105":[["1.03508e+02","3.54813e+01","3.84803e+01","1.46233e+01"],["1.03491e+02","7.07946e+01","2.65376e+01","1.99776e+01"]]}
for T,i,j in [('80',0,5),('85',0,5),('105',51,57)]:
 rows=RAW[T]
 if len(argv)>1 and argv[1]!='-':
  lines=(Path(argv[1])/'new_method'/'Data'/('T'+T+'.txt')).read_text().splitlines()
  entries=[lines[2+k].split() for k in [i,j]]
  assert [int(z[0]) for z in entries]==[i,j]
  assert [[z[k] for k in [1,3,10,11]] for z in entries]==rows
 (Ta,f,s,l),(Tb,g,t,m)=[list(map(F,v)) for v in rows]
 assert Ta>Tb and g>f
 if T!='105':
  w=F('1.14') if T=='80' else F('1.15'); target=460 if T=='80' else 480
  e=F('.02'); x=w-1
  q=w*g/f
  P=max(0,abs(t-s)-e*(t+s));Q=max(0,abs(m-l)-e*(m+l))
  assert P**2+Q**2>(q+1/q-2)*(1+e)**2*l*m
  a=Ta+F('273.15'); b=Tb+F('273.15')
  assert F('8.31')*(x-x*x/2)/(1/b-1/a)>target*1000
  print(T,'shift ratio strictly greater than',str(float(w)),'and conditional Arrhenius kJ/mol >',target)
 else:
  assert g/f*(1-2*(Ta-Tb+F('.2')))>1
  e=F('.183'); assert s*(1-e)>t*(1+e)
  print(T,'temperature-uncertainty/order witness survives at',str(float(e)))
print('PASS')
