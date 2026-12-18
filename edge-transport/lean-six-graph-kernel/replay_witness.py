"""Optional provenance replay. Not used by the Lean kernel to establish soundness."""
from hashlib import sha256
from pathlib import Path
import re
import sys

if len(sys.argv) != 2:
    raise SystemExit("usage: python3 -B replay_witness.py ORIGINAL-check.py")
src = Path(sys.argv[1]).read_bytes()
digest = "329411b62a96da5e3df5d29274cd6372dbd4448a95180415198d5d6e755f0990"
if sha256(src).hexdigest() != digest:
    raise SystemExit("wrong public checker bytes; use the exact pinned commit in README")
text = src.decode()
old = "return LA/norms,UB/norms"
if text.count(old) != 1:
    raise SystemExit("unexpected public checker return expression")
scope = {"__name__": "_pinned_verifier"}
# Only a return-value hook: keeps the original feasibility checks and reconstruction.
exec(text.replace(old, "return q,[Q*v[i]+w[part[i]] for i in range(N)]"), scope)
packed = Path(__file__).with_name("Packed.lean").read_text()
for k, e in enumerate(((1,1,1), (1,-1,0))):
    flow, potential = scope["certify"](e)
    for name, expected in (("flow", flow), ("potential", potential)):
        prefix = f"def {name}{k}Pack "
        [line] = [s for s in packed.splitlines() if s.startswith(prefix)]
        lanes = [int(z) for z in re.findall(r"[0-9]{40,}", line)]
        observed = [((n >> (48*j)) % (1 << 48)) - (1 << 47)
                    for n in lanes for j in range(16)]
        if observed != expected:
            raise SystemExit(f"{name}{k}: mismatched witness")
        print(f"{name}{k}: {len(expected)} integers exactly identical")
