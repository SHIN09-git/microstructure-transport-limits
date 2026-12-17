# Active boundary registration separates the matched-cut two-point pair

Research draft, not peer reviewed.

Take the periodic exact binary layouts H and K from [the matched-cut construction](matched-cut-two-point.md), with side L a positive multiple of 48, L≥48. The phase at an adaptively selected voxel is read exactly. The axis x and both possible templates are known; their integer torus translation and which template is present are unknown. At fixed confidence 1−δ>1/2 the worst-case query complexities for classification are **Θ(log L) adaptive and Θ(L) nonadaptive**. Upper bounds are deterministic and succeed on every translation; lower bounds apply even to randomized bounded-query designs. Each material has two connected three-way winding phases and precisely the same full oriented binary two-point table and x face cut. For η≤L⁻³ these classifications allow selecting the correct entry of the two-template conductivity model even as the directional gap grows at least linearly in L. This is a promise-model and exact label result, not an imaging accuracy guarantee, a realistic conductivity-measurement complexity or a bound for unknown rotations.

## Deterministic active upper bound

Set s=L/16, t=L/2. Test each of 16 x-parallel lines at y=js, j=0,…,15, and z=0. Call a line clean when its transverse coordinate avoids the projection of the pipe, the notch and B. On a clean line the field is an exact half-period slab (possibly complemented and translated).

At most four of these y positions lie in the y-band of the pipe: it uses exactly L/4−2 consecutive possible y values from first to last row. The notch U uses L/12 full y rows and possibly one partial row, because floor((M−t)/(L/4))=L/12. Its y-band meets at most two positions of spacing s. The B column costs at most one additional line. These bounds are true even after shifts that wrap the y coordinate. Thus **at least nine of sixteen** lines are clean, independent of all three translation coordinates. Using bands rather than the actual transverse shadows is sufficient.

On each line read x=0 and x=t. If these two labels are opposite, cyclically order the two sampled points so the first is low and the second high, then binary search the rising slab boundary within the interval of length t. Otherwise discard that line's information and assign it an arbitrary vote. For a clean line this takes at most ceil(log₂ t)+2 queries and locates the rising plane exactly. Dirty lines need not satisfy monotonicity and cannot spoil a strict clean majority.

At the inferred plane read the 16×16 transverse product grid (js,ks), j,k=0,…,15. For H the rising plane is original x=0: the low notch includes a rectangle of full length L/12 in y and L/4 in z. Every translate of that rectangle contains at least one grid y and four grid z values, so there are at least four low reads. For K the rising plane is original x=t: it is all high except the single inlet voxel, hence at most one low read. Vote H if at least two are low; then use the majority of the sixteen votes. Every clean line votes correctly. The cost is at most 16[ceil(log₂(L/2))+258]. It can be reduced by pooling repeated plane probes but the bound does not require sharing. The deterministic nonadaptive upper bound simply pre-reads the full x line at every product-grid coordinate, at cost 256L, and runs the same decision rule on the recorded labels.

## Lower bounds, including adaptive random choices

Use equal prior on the templates. Couple translate of H by uniform g with translate of K by g−(t,0,0); their underlying half-period slabs coincide, because complementing a half slab shifts it by t. Relative to its reference slab H differs at precisely M high pipe voxels plus M removed voxels (t column voxels plus the M−t notch), and K differs by the same count. Thus in the coupled experiment a fixed query from the entire lattice encounters disagreement with probability at most 4M/L³. By the union bound, any nonadaptive design making q queries gives total variation between its transcript distributions at most 4Mq/L³. This includes randomized designs by conditioning on the random seed and preserving the common seed in the coupling.

For an adaptive deterministic depth-q binary decision tree, expose all its at most 2^q−1 query locations before sampling the shift. Under the same coupling, as long as no query sees different labels the paths agree. The difference probability is at most 4M(2^q−1)/L³. Condition again on random seed to obtain the same inequality for any randomized capped strategy. Achieving worst-case success at least 1−δ requires transcript total variation at least 1−2δ, so
$$
 q_{\rm nonadap}\ge \frac{(1-2\delta)L^3}{4M},\qquad
 q_{\rm adap}\ge \log_2\!\left(1+\frac{(1-2\delta)L^3}{4M}\right).
$$

Since M=L²/48+3L/4−3, these give the claimed orders. For a worst-instance expected rather than capped budget, truncate at a sufficiently large constant times the expected budget and use Markov's inequality; at fixed δ<1/2 a strictly positive distinguishing advantage remains, giving the same orders. Finally, the one- and two-query transcript laws in fact coincide exactly even for an adaptive two-query rule: condition on the first observation and use equality of the fixed-site binary joint law for every second location the rule could choose. Large-sample lower orders use the coupled geometry, not only this two-query identity.

Reproduce: `python3 -B registered_pair_check.py`, using the earlier matched-cut construction script in the same directory. The script tests clean majority and rising-plane grid signatures across all 48² transverse shifts at L=48; seeded larger cases test the full binary-search decision rule. It does not compute continuum coefficients.
