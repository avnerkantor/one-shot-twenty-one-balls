# The earlier run of the break ensemble

These four files are the Monte Carlo run of the break that the
Intelligencer article and release v2.3 report (30,000 strokes; counts
18489, 7811, 2564, 814, 251, 58, 10, 3 for 0 to 7 balls; slope -0.569).

They are kept for the record and are not the data of the technical
paper's Table 1, for two reasons.

- The run was made before 2026-11-15, when `opening_rack` in
  `model/model_sim.py` placed the pink at `x = 2.667` m and the apex of
  the pack behind that point. The regulation place is `3L/4 = 2.67675`
  m, so the pink and all fifteen reds stood 9.75 mm short of it.
- The run was resumed several times, and each resumption reseeded the
  generator with `seed + n_done`. The `seed` field (20314712) is the
  default 20260712 plus those increments, and no single invocation
  reproduces the stream.

The run of 2026-12-22 in the parent folder uses the rack as the paper
defines it and one seed. The two agree within sampling error.
