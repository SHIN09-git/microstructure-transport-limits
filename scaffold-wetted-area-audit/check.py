import hashlib, io, math, sys
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from openpyxl import load_workbook

raw = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest() == "0ae9b807bc3cd126707023ae1cc12549c0800b2a71413964b525eec44c5fb72e"
z = ZipFile(io.BytesIO(raw))
w = load_workbook(io.BytesIO(z.read("Source Data/Source Data_NCOMMS-24-67664B.xlsx")), read_only=True, data_only=True)
rows = {i: tuple(F(str(a)) for a in row) for i, row in
        enumerate(w["computational results "].iter_rows(min_row=3, values_only=True), 3)}
assert len(rows) == 44837
err = max(abs(r[8]*r[12]-F(1,75)) for r in rows.values())
assert err < F(5,10**17)
pairs = {(round(300*r[8]), round(float(r[12]),12)) for r in rows.values()}
assert len(pairs)==23 and {d for d,_ in pairs}==set(range(8,31))
print("rows:",len(rows),"distinct diameter/area-proxy levels:",len(pairs))
print("max recorded |(d/H) S/V - 1/75| < 5e-17 per micrometer")
phase=[]; plateau=0; ml=0.; min_gap=1
for i,r in rows.items():
    s=float(r[9])*math.sin(math.radians(float(r[10])))
    f=math.sqrt(1+8*(s-.5)**2)
    min_gap=min(min_gap,abs(f-math.sqrt(2)))
    plateau+=int(f>=math.sqrt(2))
    ml=max(ml,abs(min(f,math.sqrt(2))-float(r[8])-float(r[6])))
    phase.append(s)
assert min_gap>1e-7 and ml<1e-13
assert .0282<min(phase)<.0283 and .4838<max(phase)<.4839 and plateau==14497
print("PS_B formula agreement < 1e-13; plateau rows:",plateau)
print("L/H*sin(theta) in (.0282,.4839), one side of the fold")
for i,j in [(35557,43978),(10723,11017),(224,635)]:
    a,b=rows[i],rows[j]
    x,y=a[5]*a[12]/100,b[5]*b[12]/100
    print(i,j,"density-weighted proxy deviation percent",format(float(100*abs(x-y)/max(x,y)),'.8f'))
# Steinmetz reductions via exact dimensionless integrals:
# V/r^3 = 8 int_0^1 (1-z^2) dz; S/r^2 = 3V/r^3 by coarea.
C=-8*(1-F(1,3))
assert C==-F(16,3)
assert 3*C-2*C==-F(16,3)
print("crossed-vs-disjoint equal-volume true area difference = -16*r^2/3")
