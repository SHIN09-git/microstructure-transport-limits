# Two-batch constant-factor prediction despite unknown coded edits

Research draft. The materials promise here is the
[CRT coded family](https://github.com/SHIN09-git/microstructure-transport-limits/blob/6e1bcc9c0a82872ca7105a470e400af6061ac1c0/edge-transport/crt-independent-gate-edits.md)
in its nominal thick-guard version. The sample's class and independent
nuisance choices are unknown; all layout data, the material direction,
phase contrast, and scales are known. Without noise, two batches of
point labels determine the class for any unknown translation using
\(O_N(r^{-1/2})\) total reads at \(R=\sqrt r\).
Together with the uniform [conductivity brackets](https://github.com/SHIN09-git/microstructure-transport-limits/blob/2f93567d87a3b7535751d8e90c81a1d4589804e8/edge-transport/coded-gate-leakage.md)
this gives a certified constant-factor interval for \(K_{xx}\)
without identifying any of the nuisance codes. Query constants
depend on the fixed finite architecture \(N\); the promise does not
cover arbitrary material images, unknown orientation, arbitrary
deformations, or physical measurements.

## First batch: coarse registration, no adaptive bisection

Use the [two-probe stripe isolation](https://github.com/SHIN09-git/microstructure-transport-limits/blob/0458a9798e44336446f065bbc62a0bd35a823b7a/edge-transport/d7-adaptive-registration.md).
Assume its selected dominant smooth maximum and a generic ordinary
row spacing signature, choosing the enlarged finite row list including
nuisance rows in the same way. The generic displacement for each
axis is chosen from the full list of its ordinary and guard bands.
New nuisance-coded gates are entirely within the prescribed tube
bands, so the exact two-read AND in either transverse direction
still isolates the common stripe independent of every code.

Plan the first batch before observing any labels. Use a fixed x grid
finer than the known merge and gate plateau spacings by a small
constant; pair it separately with the z mesh of width
\(\epsilon R\) for the horizontal stripe tests and the y mesh
of width \(\epsilon R\) for the vertical tests. Do **not** take
their Cartesian product in both transverse coordinates.
Because the horizontal read is an AND independent of y and the
vertical one is independent of z, each planned location takes
two point labels. The two arrays thus have \(O_N(1/R)\) entries
combined. Horizontal wide ordinary runs give the z center to
\(O(\epsilon R)\); an x run at that z position determines the
axial merge center to within the fixed x mesh. At that x-grid
position (or its nearest neighbor to the midpoint of the axial
run), the vertical stripe widths are flat in x; this column
already belongs to the first batch. Use the ordinary y run
midpoints and cyclic spacing signature to estimate the fractional
y offset to \(O(\epsilon R)\). All retained spacings and
midpoint choices are fixed geometry data. The recovered axial
precision need not shrink with \(R\): only the relative positions
of the interiors of the eight fixed axial windows matter.

## Second batch: class decoder and interval

Choose one addressed macrocell (remaining integer macro shifts
may be unknown). In that cell measure the eight gate bits per
original backbone row inside their fixed axial plateaus,
at transverse radius \(R/2\) and away from interfaces. The
first batch's fractional error keeps all these reads well
outside the narrow \(r\)-core and inside the radius-\(R\)
ordinary tube, and clear of gate taper ends. The resulting
gate bits do not depend on any nuisance code, all of which
lie in additional disjoint rows. The presence versus absence
of one all-strong original row in the addressed macrocell
outputs the backbone class. Thus the second batch has at most
eight times the fixed original row count, independent of the
fine length scale. No subsequent adaptivity is needed.

Use the conductivity intervals
\([c_N(r+\eta),C_N(r+\eta)]\) in the strong class and
\([c_N(r^{3/2}+\eta),C_N(r^{3/2}+\eta)]\) in the weak class,
with the uniform positive constants from the model variational
bounds. These are constant-multiple intervals in one specified
direction; no cost of a new specimen PDE solve is hidden in the
query count. The intervals are disjoint at sufficiently
strong joint contrast \(\eta=o(r)\); if not separated, the
classification is still correct, but the bulk transport gap
need not be large. Even if the classes contain exponentially
many coded choices, the decoder need not inspect those rows.
The constants are **not** asserted uniform in the number of
modules or micro-architectural complexity.

A nonadaptive budget \(\Omega_N(1/r)\) is still necessary to
produce narrower-than-cross-class intervals with fixed success
advantage in the strongly separated regime: restrict to any
two fixed opposing code choices, randomize equal classes and
their uniform translation, and couple their shifts. Their
registered symmetric difference is \(O_N(r)\), so an \(n\)-query
fixed plan has transcript TV at most \(C_N nr\). The two adaptive
batches break that bound by first estimating the coarse
location information from the common structure only.
