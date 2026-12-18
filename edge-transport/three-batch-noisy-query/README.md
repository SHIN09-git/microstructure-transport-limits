# Matching three-batch phase-query complexity for the thick D7 pair

R is the width scale of the known nominal templates; r=R^2.
At fixed confidence and p in [1/4,1/2), the strict three-batch budget
has order (1-2p)^-2 R^-1 log log(4/R). The same problem has order
(1-2p)^-2 R^-1 log(2/R) for two batches and (1-2p)^-2 R^-1
with unrestricted adaptivity. In each batch all coordinates and repeat
counts are fixed before any answer from that batch. A fixed worst-case
budget is assumed, not merely expected cost.

upper.md gives a budget and error guarantee with residual positional
jitter at most cR and a known conditional correctness-gap lower bound:
fresh independence is sufficient but unnecessary, as long as the
error probability after choosing the actual point stays conditionally
below the stated bound given the entire preceding history. A fixed
common positional bias can be absorbed into unknown translation.

lower.md gives the matching rate at fixed confidence on the IID symmetric
subclass with p in [1/4,1/2) at zero positional residual. The upper/lower
match for the broader minimax promise by taking gamma=1-2p. Analytical
truncations are not part of the algorithm's observations. The proof
distinguishes joint diagnostic lists, one-axis high-support lists and
the terminal diagnostic list, and states the direction of each KL.

For confidence alpha, the upper spends an additional order
gamma^-2 R^-1 log(2/alpha). For separate class errors at most alpha in
the same IID high-noise regime, the prior unrestricted-adaptive KL
lower bound supplies that term. The maximum of the two lower bounds
matches their sum up to a fixed factor.

Offline replay (standard-library Python):
    python upper_check.py | cmp - upper_replay.txt
    python lower_check.py | cmp - lower_replay.txt

These are elementary arithmetic and scaling checks, not experiments
or resolution of an arbitrary digitized specimen. This is neither an
instrument calibration nor a manufacturing-tolerance guarantee.
