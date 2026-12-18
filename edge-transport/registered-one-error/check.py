"""Offline exact certificate; accepts only the hash-pinned upstream file."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from argparse import ArgumentParser
from types import ModuleType

L=256
N=L**3
C=10**6
if not __debug__:
    raise SystemExit("Run with assertions enabled.")
parser = ArgumentParser(description=__doc__)
parser.add_argument("pinned_module", type=Path, help="exact registered_probe.py extracted with git show")
args = parser.parse_args()
expected = "a88bbb7002b7a37504a4a662099e1c5de61e3fdd396b3162aa0d0aa93a66ed15"
try:
    source = args.pinned_module.read_bytes()
except OSError:
    parser.error("cannot read the pinned source file")
if sha256(source).hexdigest() != expected:
    parser.error("pinned source SHA-256 mismatch")
# Execute the same bytes that passed the hash, without import-cache discovery.
b = ModuleType("pinned_registered_probe")
b.__file__ = str(args.pinned_module)
exec(compile(source, str(args.pinned_module), "exec"), b.__dict__)
ys=range(-128,128)
def p(i,pair): return ((128+i)%L, pair[0]%L, pair[1]%L)
A={(y,z) for y,z in b.ZERO|b.OUTER}
B={(y,z) for y,z in b.ZERO|b.INNER}
assert len(A^B)==8
seam=tuple(p(0,q) for q in product(ys,repeat=2))
cores,patches,D,ring=b.regions(7)
collar={p(i,q) for i in range(-100,101) for q in patches-cores}
plateau={p(i,q) for i in range(-100,101) for q in cores}
layer={p(i,q) for i in range(-3,4) for q in product(ys,repeat=2)}
outside={p(i,q) for i in range(-3,4) for q in product(ys,repeat=2) if q not in D}
band={p(i,q) for i in range(-3,4) for q in D|ring}
low=collar|outside
original_B=set(seam)|plateau|collar|layer
protected=collar|(band&original_B)
far=low-protected
assert len(collar)==72*201 and len(band)==7*(305+240)
assert protected <= original_B and len(protected) <= 18287
assert far=={p(i,q) for i in range(-3,4) for q in product(ys,repeat=2) if q not in D|ring}
assert not (low&plateau)
R=1+F(5,3)+F(5,3)*(F(1,2)-F(1,20))+F(235,400)
lo=3/(L*R)
U0=b.endpoints(3)[1][1]
assert U0==F(3614393473,24132864000000)
hi=U0+F(1,49*L)+F(2,201**2*L)
assert lo==F(180,61504) and lo/hi>F(1274,100)
assert 498471*100<3*N
def tube(center):
    y,z=center
    return {p(i,(y+(1 if y>0 else -1)*a,z+(1 if z>0 else -1)*d))
            for i in ys for a,d in product(range(-min(abs(i),10),min(abs(i),10)),repeat=2)}|{p(0,center)}
tubes=tuple(tube(q) for q in sorted(b.OUTER))
assert len(set.union(*tubes))==sum(map(len,tubes))
assert len(set(seam).union(*tubes))<=455719

class Reject(Exception): pass

def certify(reader):
    cache={}; count=0; ties=0; suspect=0
    def sample(k):
        nonlocal count
        count+=1
        if 100*count>=3*N: raise Reject('read budget')
        ans=reader(*k)
        if ans not in (0,1): raise Reject('not binary')
        return int(ans)
    def first(k):
        if k not in cache: cache[k]=sample(k)
        return cache[k]
    def repair(k,bit):
        nonlocal suspect
        if first(k)==bit: return
        suspect+=1
        if suspect>1: raise Reject('second ordinary discrepancy')
        if int(sample(k)+sample(k)+first(k)>=2)!=bit: raise Reject('confirmed ordinary violation')
    observed={(y,z) for y,z in product(ys,repeat=2) if first(p(0,(y,z)))}
    ok=[branch for branch,mask in [('A',A),('B',B)] if len(observed^mask)<=1]
    if len(ok)!=1: raise Reject('seam radius')
    branch=ok[0]
    if branch=='A':
        for tube_ in tubes:
            for k in sorted(tube_): repair(k,1)
        assert count<=455721
        return branch,lo,count,ties,suspect
    for k in sorted(original_B): first(k)
    for k in sorted(protected):
        u=first(k); v=sample(k)
        if u!=v:
            ties+=1
            if ties>1: raise Reject('second protected tiebreak')
            u=sample(k) # among three, third is majority given first pair disagree
        if k in low and u: raise Reject('confirmed protected high')
    for k in sorted(far): repair(k,0)
    if sum(first(k) for k in plateau)>1102: raise Reject('plateau above 1102')
    assert count<=498471
    return branch,hi,count,ties,suspect

def run(matrix,flip=None,actual=None,error_at=0,persistent=False):
    logs=Counter()
    def read(*k):
        logs[k]+=1
        v=int(matrix[k])
        if actual and k in actual: v=actual[k]
        if k==flip and (persistent or logs[k]==error_at): v=1-v
        return v
    result=certify(read)
    assert result[2]==sum(logs.values())
    return result,logs

for name, (a,m) in b.fixtures():
    if name in b.DIGESTS:
        assert tuple(sha256(t.tobytes()).hexdigest() for t in (a,m))==b.DIGESTS[name]
    print(name,run(a)[0][2],run(m)[0][2])
    if name=='base': MA,MB=a,m

def check(name,mat,expected,*args,**kw):
    result, logs=run(mat,*args,**kw)
    assert result[0]==expected, result
    print(name, *result)

# Seam mismatch may also be a support mismatch. Target x coordinate is interpreted periodically.
seamA=p(0,sorted(b.OUTER)[0])
check('seam A device error',MA,'A',seamA,error_at=1)
check('seam B device error',MB,'B',p(0,sorted(b.INNER)[0]),error_at=1)
k=next(k for k in sorted(tubes[0]) if k[0]!=128)
check('tube A device error',MA,'A',k,error_at=1)
co=next(k for k in sorted(collar) if k[0] not in range(125,132))
check('collar B first error',MB,'B',co,error_at=1)
check('collar B second error',MB,'B',co,error_at=2)
fa=next(k for k in sorted(far) if k[0]!=128)
check('far B ordinary error',MB,'B',fa,error_at=1)
# Count exactly M+1 after one false high: benign promised-inequality boundary.
extra=sorted(k for k in plateau if not MB[k] and k[0]!=128)
assign={k:1 for k in extra[:1101-sum(int(MB[k]) for k in plateau)]}
k=next(k for k in extra if k not in assign)
check('plateau B observed M+1',MB,'B',k,assign,error_at=1)
# One hidden high, arbitrary compatible completion; exactly one tube may be affected.
check('A hidden drop accepted',MA,'A',next(k for k in sorted(tubes[0]) if k[0]!=128),
      {next(k for k in sorted(tubes[0]) if k[0]!=128):0},error_at=1)
check('B hidden far high accepted',MB,'B',fa,{fa:1},error_at=1)
check('B true M+2 hidden one',MB,'B',extra[len(assign)+1],
      assign|{extra[len(assign)]:1,extra[len(assign)+1]:1},error_at=1)
try: run(MB,co,{co:1},error_at=1)
except Reject: print('B real collar violation detected by single-error recheck')
else: raise AssertionError('real collar violation undetected')
# Persistent wrong replies to one actual high collar coordinate evade the global event model.
check('OUT OF MODEL persistent collar lies',MB,'B',co,{co:1},persistent=True)
print('supports',len(protected),len(original_B),len(far), 'exact',lo,hi,lo/hi)
