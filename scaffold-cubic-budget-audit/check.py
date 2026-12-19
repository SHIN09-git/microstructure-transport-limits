import hashlib
import io
import sys
from bisect import bisect_left, bisect_right
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from zipfile import ZipFile

from openpyxl import load_workbook

ZIPSHA = "0ae9b807bc3cd126707023ae1cc12549c0800b2a71413964b525eec44c5fb72e"
raw = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest() == ZIPSHA
z = ZipFile(io.BytesIO(raw))
w = load_workbook(io.BytesIO(z.read("Source Data/Source Data_NCOMMS-24-67664B.xlsx")),
                  read_only=True, data_only=True)
rows = {i: tuple(Decimal(str(x)) for x in row) for i, row in enumerate(
    w["computational results "].iter_rows(min_row=3, values_only=True), 3)}
assert len(rows) == 44837
for row in rows.values():
    assert len(row) == 13 and all(x.is_finite() for x in row)

D = lambda a,b: abs(a-b)/max(abs(a),abs(b))
f = lambda i,j: Fraction(rows[i][j])
cols=(0,3,4,5,6,11,12)
assert all(row[j]>0 for row in rows.values() for j in cols)
lo=[i for i in rows if rows[i][2]<Decimal("-.09")]
hi=[i for i in rows if rows[i][2]>Decimal(".09")]
print("rows and strict sign groups:",len(rows),len(lo),len(hi))
assert (len(lo),len(hi))==(2627,32956)

# Exact terminal decimals, not a statement about computational discretization accuracy.
coeff={}
for j in cols:
    ex = min(row[j].as_tuple().exponent for row in rows.values())
    coeff[j]={i:int(row[j].scaleb(-ex)) for i,row in rows.items()}
err = max(abs(f(i,3)*f(i,0)/(2*f(i,4)*(1+f(i,2))) -
              Fraction(10,29)) for i in rows)
assert err<Fraction(4,10**15)
print("common normalization 10/29; max absolute decimal residual < 4e-15")

# For fixed q = p/Q, coordinate condition is (Q-p)*max <= Q*min.
# First-coordinate integer monotone index cannot lose a feasible pair.
sort=sorted((coeff[0][i],i) for i in hi); keys=[x for x,_ in sort]
def certify(jcols,wit):
    q=max(D(f(wit[0],j),f(wit[1],j)) for j in jcols)
    P,Q=q.numerator, q.denominator
    hits=[]; checks=0
    for i in lo:
        a=coeff[0][i]
        x=(a*(Q-P)+Q-1)//Q
        y=a*Q//(Q-P)
        for _,k in sort[bisect_left(keys,x):bisect_right(keys,y)]:
            checks+=1
            s=[Q*min(coeff[j][i],coeff[j][k])-(Q-P)*max(coeff[j][i],coeff[j][k])
               for j in jcols]
            if min(s)>=0:
                assert min(s)==0, ("strictly better",i,k,q)
                hits.append((i,k))
    assert wit in hits
    print(jcols,"optimum percent",format(float(100*q),".10f"),"exact",q,"pairs",hits,
          "first-coordinate candidates",checks)
certify((0,3,4),(26068,22286))
certify(cols,(2996,3319))
# Density pair identification: each geometry lies in the printed precision boxes.
for i,a,b,d in [(35557,"97.03","97.54",24),(43978,"86.81","132.73",30)]:
    assert abs(rows[i][10]-Decimal(a))<Decimal(".005")
    assert abs(300*rows[i][9]-Decimal(b))<Decimal(".005")
    assert abs(300*rows[i][8]-Decimal(d))<Decimal(".000001")
    matches=[k for k,r in rows.items() if abs(r[10]-Decimal(a))<Decimal(".005")
             and abs(300*r[9]-Decimal(b))<Decimal(".005")
             and abs(300*r[8]-Decimal(d))<Decimal(".000001")]
    assert matches == [i]
i,k=35557,43978
mvars=[D(f(i,j),f(k,j)) for j in (0,2,3,4,6,11,12)]
print("Table 4 PS_B deviation percent",format(float(100*mvars[4]),".10f"))
print("Table 4 G deviation percent",format(float(100*mvars[3]),".10f"))
print("Table 4 matching average, including equal connectivity and excluding density and k",
      format(float(100*sum(mvars)/8),".10f"))
assert Fraction(12,100)<mvars[4]<Fraction(13,100)
assert Fraction(9,100)<sum(mvars)/8<Fraction(10,100)
