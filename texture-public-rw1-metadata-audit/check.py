import base64, math, struct, re
files=[["AcAR110p.rw1","kgFFeHBvcnRlZCBieSBYJ1BlcnQgU1c7IGhrbDoxIDEgMSAgICAgICAgAAAAAAAAAAAAAAAAg2kYPiKm+D8oAB4ADwBQAEFjZXJvIGVtYQAAAAAAAAAAAAAAdlipAgEAEgBJAAAAAAAAAAAAAAAAAABAVUAAAAAAAAAUQAAAAAAAAAAAAAAAAACAdkAAAAAAAAAUQAAAAAAAAABAAAAAAAAAAEAAAAEAAABvAAAAAAAAAAAAAAAAAAAAZ2ZmZmZmRkA=","00265d9991e274cff983a2bc11bb3ed37dd2af2e","a25c64c0c582a6453a5e838bbf64e2ad8eb85e6f3c7eb42e14db889499727f85",3034],["AcAR200p.rw1","kgFFeHBvcnRlZCBieSBYJ1BlcnQgU1c7IGhrbDoyIDAgMCAgICAgICAgAAAAAAAAAAAAAAAAg2kYPiKm+D8oAB4ADwBQAEFjZXJvIGVtYQAAAAAAAAAAAAAAdljjAgEAEgBJAAAAAAAAAAAAAAAAAABAVUAAAAAAAAAUQAAAAAAAAAAAAAAAAACAdkAAAAAAAAAUQAAAAAAAAABAAAAAAAAAAEAAAAEAAADIAAAAAAAAAAAAAAAAAAAAmpmZmZlJUEA=","78dea57c421e61c58dd87e7a11376ef049c751c2","e5f2f01566f799628b66f013e3add8ae4421923752b234b3b65e61fb85b4fa3c",3034],["AcAR211p.rw1","kgFFeHBvcnRlZCBieSBYJ1BlcnQgU1c7IGhrbDoyIDIgMCAgICAgICAgAAAAAAAAAAAAAAAAg2kYPiKm+D8oAB4ADwBQAEFjZXJvIGVtYQAAAAAAAAAAAAAAdlgcAwEAEgBJAAAAAAAAAAAAAAAAAABAVUAAAAAAAAAUQAAAAAAAAAAAAAAAAACAdkAAAAAAAAAUQAAAAAAAAABAAAAAAAAAAEAAAAEAAADcAAAAAAAAAAAAAAAAAAAAPgrXo3CdVEA=","5803c1705a4a3469b7e207d57f2112a2addc1961","10ee612097925f494c73be11411e363cac48189de6e96137ca6b1ec527ac2b49",3034]]
afs=[];ahs=[]
def cubic(h):
    s=sum(x*x for x in h)
    return sum(x**4 for x in h)/s**2-.6
for fn,b,gsha,sha,l in files:
    x=base64.b64decode(b)
    h=tuple(map(int,re.search(rb'hkl:(\d+) (\d+) (\d+)',x).groups()))
    f=tuple(int(a) for a in re.search(r'(\d{3})p\.rw1',fn).group(1))
    lam=struct.unpack_from('<d',x,54)[0]
    th=struct.unpack_from('<d',x,186)[0]
    d=lam/(2*math.sin(th*math.pi/360))
    afs.append(d*math.sqrt(sum(a*a for a in f)))
    ahs.append(d*math.sqrt(sum(a*a for a in h)))
    assert len(x)==194 and l==3034 and (l-406)//2==73*18
    print(fn, 'header',''.join(map(str,h)), '2theta',f'{th:.2f}', 'a(fname)',f'{afs[-1]:.5f}', 'a(header)',f'{ahs[-1]:.5f}', 'K4 fname/header',f'{cubic(f):+.5f}/{cubic(h):+.5f}')
assert (max(afs)-min(afs))/min(afs)<.003
assert (max(ahs)-min(ahs))/min(ahs)>.15
print('pinned RW1 byte-prefix metadata and cubic Bragg candidate checks: PASS')
