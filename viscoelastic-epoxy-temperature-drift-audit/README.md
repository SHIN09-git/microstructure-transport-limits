# Can reported intra-sweep temperature drift repair the epoxy compatibility witnesses?

Author self-check and conditional sensitivity audit; no new measurement. Data credit Mahdi Tayyebati [DTU 10.11583/DTU.34023324](https://doi.org/10.11583/DTU.34023324), CC BY 4.0, files [pinned](https://github.com/MahdiTBT/sgw-tts/tree/ceb1bdecac993c671e609a3f28a68c9b01ef80ec/new_method/Data). The [whole-sweep certificate](../viscoelastic-epoxy-whole-sweep-certificates/README.md) assumes stationarity within each nominal scan. Here the model may horizontally shift *each row* to C(i f a(T)), where true specimen T may differ from setpoint (or reported specimen temperature), but the common positive relaxation spectrum is unchanged. This larger model still excludes temperature-dependent vertical shift, instrument cross-talk, and thermal history; conclusions are conditional.

## Row pairs at nominal 80 and 85 °C

Take rows 0 and 5 in each sweep, with true specimen temperatures assumed to be the printed specimen temperatures. If a(T) is nonincreasing (as in a positive-activation Arrhenius shift) and both modulus components can be perturbed by ±2% relative to the observed readings, the [two-point determinant inequality](../viscoelastic-epoxy-passivity-audit/README.md) requires

- 80 °C: a(T_row5)/a(T_row0) > 1.14;
- 85 °C: a(T_row5)/a(T_row0) > 1.15.

Indeed both reported temperatures fall, so the reduced frequency ratio q' starts at observed f5/f0>1, and the factor q'+1/q'−2 on the right side of the determinant bound increases with q'. Evaluate that right side at the proposed upper tested ratio (1.14 or 1.15) times the observed frequency ratio. The exact lower bound for the left and upper loss box still violate the necessary inequality, proving these strict requirements.

If a(T)∝exp(E/(R T)) with T in kelvin, the required apparent E is then greater than **460 kJ/mol** and **480 kJ/mol** respectively. These conservative strict bounds use rational R>8.31 J mol⁻¹ K⁻¹ and log(1+x)≥x−x²/2. They are **not fitted material activation energies**, do not imply that these slopes could fit all rows, and rely on reported Ts and the chosen 2% box.

## At nominal 105 °C: monotonic storage still rules out a class

For rows 51 and 57, reported Ts decreases 103.508→103.491 °C, while frequency nearly doubles and storage falls. Fixed reported temperatures and any nonincreasing a preserve the reduced frequency order, so the same monotonicity certificate remains: ±18.3% relative equal-width component boxes cannot repair this pair.

A second statement allows either sign for the shift slope: if the true specimen temperature of each of these two rows is independently within ±0.1 °C of its **reported specimen temperature**, and log a is 2 K⁻¹-Lipschitz on the corresponding band, then reduced frequency still increases. The worst temperature separation is 0.217 K; hence q'≥q exp(−0.434)>1, the last inequality verified even using the weaker bound exp(−x)≥1−x. Storage monotonicity fails at the same 18.3% box. These are stated hypothetical uncertainty controls; their signs or magnitudes are not independently validated for the instrument or sample. No attribution of the remaining discrepancies is possible from these rows.

Run `python3 check.py | cmp - replay.txt`; with an argument pointing to the fixed upstream checkout, the checker also verifies the reported Ts and modulus fields.
