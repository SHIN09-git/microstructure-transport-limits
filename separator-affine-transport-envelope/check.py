
from fractions import Fraction as F
tau0=list(map(F,["1.92","2.10","2.75"]))
rows=[(".95",".47",["1.95","2.27","2.86"]),(".85",".41",["1.98","3.03","3.23"]),(".65",".23",["2.05","4.65","5.01"])]
names=["foam","nonwoven","stretched"]
strict=[]; shared=[]; ambiguous=[]
d=F(1,200)
for ll,ee,tt in rows:
    l=F(ll); e=F(ee); exact=1-F(1,2)/l
    assert e-d<=exact<=e+d
    main=[]; filt=[]
    for name,t0,t in zip(names,tau0,map(F,tt)):
        v=2*e*t0/t
        vmin=2*(e-d)*(t0-d)/(t+d)
        vmax=2*(e+d)*(t0+d)/(t-d)
        if vmax<l*l:
            strict.append((l,name))
            assert 2*exact*(t0+d)/(t-d)<l*l
        elif vmin<l*l<vmax:
            ambiguous.append((l,name))
        if (t0+d)/(t-d)<l*l: shared.append((l,name))
        main.append(f"{float(v):.6f}")
        filt.append(f"[{float(vmin):.6f},{float(vmax):.6f}]")
    print(f"lambda={float(l):.2f}, floor={float(l*l):.4f}: "+" ".join(main))
    print("rounding boxes: "+" ".join(filt))
assert strict==[(F(19,20),"nonwoven"),(F(17,20),"nonwoven"),(F(17,20),"stretched"),(F(13,20),"nonwoven"),(F(13,20),"stretched")]
assert ambiguous==[(F(19,20),"stretched"),(F(13,20),"foam")]
assert shared==[(F(17,20),"nonwoven")]
for l in [F(19,20),F(17,20),F(13,20)]:
    # Layer with slope m in reference, hence sin^2(phi)=m^2/(1+m^2).
    m=F(1,100)
    ratio=(l*l)*(1+m*m)/(1+l*l*m*m)
    assert l*l<ratio<1 and ratio-l*l<F(1,10000)
print("five strict affine-only exclusions; two rounding-straddling rows")
print("separate uniform multiplier null: one strict exclusion")
print("tilted-layer ratios approach and lie above the sharp affine floor")
