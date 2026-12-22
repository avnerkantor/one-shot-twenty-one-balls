# One Shot, Twenty-One Balls

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23816266.svg)](https://doi.org/10.5281/zenodo.23816266)

**Can a single stroke of snooker clear all twenty-one object balls?**

Snooker folklore says no. This repository accompanies a short mathematics
paper showing that, in a fully specified idealized model of billiard
dynamics, the answer is *yes in principle* and *never in practice*. It
contains the computer-assisted proofs of the first half (a certified
witness, the ribbon of successful strokes, its window of directions and
its lower edge in speed) and the simulations behind the second.

<p align="center">
  <img src="figures/witness_clearance.gif" width="720"
       alt="A single cue stroke pocketing all 21 object balls, animated.">
</p>

## What is proved

**Theorem (computer-assisted).** For the table layout in
[`proof/witness_21.json`](proof/witness_21.json), every cue stroke with

* speed `V0` within `1e-90` m/s of `V0*`, and
* direction `phi` within `1e-90` rad of `phi*`

pockets all 21 object balls in Model M. So the set of winning strokes
has positive measure.

**Stronger: a long, thin ribbon.** Every stroke with speed anywhere in
`[V0* - 2.3, V0* + 0.1]` (about 9.6 to 12 m/s, the top of the model's
shot range) and direction within `1e-90` rad of `phi*` also pots all 21.
Almost any strength works, but the aim has to be right to 90 decimal
places. (The true window of directions is certified below: it is
`9.481e-43` rad wide.) This follows from a geometric fact about this
witness. Every collision
is a moving ball striking a ball at rest, so every ball's path is the
same polyline whatever the speed; only the timing changes.
[`proof/certify_strip.py`](proof/certify_strip.py) proves that the
paths are as planned for the whole angle box. It also proves that no
two balls are ever within one diameter of each other at the same
instant for any speed in the range.

**The window of directions.** Take the strokes that realise the witness's
event list (every object ball has exactly its events of the list, in order, and
the cue ball has its own first). The connected set of them that contains
the witness stroke
has directions in `phi* + [-4.3586e-44, 9.0454e-43]` rad, a window
`9.481e-43` rad wide to four significant figures, at every speed in
the ribbon. [`proof/certify_window.py`](proof/certify_window.py)
certifies the whole rectangle of speeds times directions using
first-order centred forms in the direction, which the plain box method
cannot do (boxes of half-width `1e-88` are already undecided), and
[`proof/certify_miss.py`](proof/certify_miss.py) certifies that just
outside the window, at `phi* + 9.0455e-43` and `phi* - 4.3587e-44`,
ball 21 reaches a cushion line inside the pocket jaws before the pocket
disk, at any speed. Its `interval` mode, with the geometry in centred
forms, certifies the same miss on the whole intervals
`phi* + [9.0455e-43, 1.6e-42]` and `phi* + [-4e-43, -4.3587e-44]`.

**The lower edge.** Along a fixed skeleton every squared speed is an
affine function of `V0^2`, so the event list is lost once the
slowest ball comes to rest at the lip of its pocket, at a critical
speed `V_c(phi)`. [`proof/certify_lower.py`](proof/certify_lower.py)
encloses it: `V_c(phi*) = 9.32127016844677` m/s, and `V_c` lies in
`[9.32035, 9.32132]` m/s across the window. The rectangle
`[9.321315, 12]` m/s times the window is certified, and along `phi*`
the ribbon is certified down to `9.3212701695` m/s, which is `1.05e-9`
m/s above `V_c(phi*)`. A closed-mode certificate then reaches the edge
itself: for every direction of the window, every stroke with
`V_c(phi) < V0 <= 9.321315` realises the event list. So over the
window the strokes that realise the list are exactly those with
`V0 > V_c(phi)`, and they have Lebesgue measure between `2.5397e-42`
and `2.5407e-42` (m/s times rad).
[`analysis/first_order.py`](analysis/first_order.py) explains the size
of the window by composing first-order transfer maps along the chain;
the dominant factor per thin cut is `c*l/(2R cos(theta))`, between 16.8
and 240 in this witness, and the composed maps reproduce the exact
sensitivity of `3.184e40` m/rad to four figures.

**Every statement is verified twice.** The ribbon, window, lower-edge
and cluster certificates above come from one family of programs built
on mpmath. [`proof/verify_arb.py`](proof/verify_arb.py) verifies all of
them again in Arb ball arithmetic. It imports none of those programs
and reduces the problem differently (Taylor models with a posteriori
error bounds, set-based exclusion of cushions and pockets, speeds from
the scaling law, separating axes before any timing, its own bisection
of the speeds); it takes about a minute.
[`proof/test_verify_arb.py`](proof/test_verify_arb.py) shows that it
refuses seventeen nearby false statements. Every certificate also
follows the cue ball to the end of its motion, so the evolution is
defined to its end (a cue ball that stops exactly on a cushion line
would leave it undefined).

The box theorem is a rigorous replay of the stroke in interval
arithmetic, checked by two programs that share no code and are written
against different interval libraries (both largely with the same AI
assistant, from the same description of the model)
([`proof/crosscheck_arb.py`](proof/crosscheck_arb.py) also checks the
other statements at 56 single strokes with the Arb certifier):

| | library | file |
|---|---|---|
| certifier 1 | mpmath (`mpmath.iv`) | [`proof/certify_mpmath.py`](proof/certify_mpmath.py) |
| certifier 2 | Arb (`python-flint`), written independently from the model spec | [`proof/certify_arb.py`](proof/certify_arb.py) |

At every one of the 61 events (21 collisions, 19 cushion rebounds, 21
pocketings), each certifier proves three things for every stroke in the
box:

* the event happens at a unique, transversal instant inside an explicit
  time enclosure;
* nothing else (no other ball pair, cushion, pocket or stop) happens
  first;
* the state after the event is enclosed correctly.

Saved outputs are in [`proof/certificates/`](proof/certificates/).

> **Exact numbers.** All coordinates and shot parameters are the
> binary64 (IEEE double) values that the JSON file decodes to, taken as
> exact rationals. For example, `V0* = 11.9000000000000003552713678800500929355621337890625`,
> not the decimal 11.9. With a box this thin, the difference matters.

## Reproduce the proof (about 2 minutes for certifier 1, under a second for certifier 2)

```bash
pip install -r requirements.txt

# certifier 1: the exact stroke, then the whole box
CERT_PREC=1200 python proof/certify_mpmath.py proof/witness_21.json 0 0
CERT_PREC=1200 python proof/certify_mpmath.py proof/witness_21.json 1e-90 1e-90

# certifier 2 (independent implementation)
python proof/certify_arb.py --r 0
python proof/certify_arb.py --r 1e-90

# the speed ribbon: one sub-strip (about 40 s); the 48 sub-strips covering
# V0* + [-2.3, 0.1] are listed in proof/certificates/strip/SUMMARY.md
CERT_PREC=400 python proof/certify_strip.py -0.05 0 1e-90

# the window of directions: one speed interval of the rectangle (about 30 s);
# the 58 intervals are listed in proof/certificates/window/SUMMARY.md
CERT_PREC=400 python proof/certify_window.py 4.3586e-44 9.0454e-43 -0.05 0
# the two certified misses just outside the window
CERT_PREC=1200 python proof/certify_miss.py miss 9.0455e-43 1e-90
CERT_PREC=1200 python proof/certify_miss.py miss -4.3587e-44 1e-90
# and the misses on the two intervals that adjoin the window (a few seconds each)
python proof/certify_miss.py interval 9.0455e-43 1.6e-42
python proof/certify_miss.py interval -4e-43 -4.3587e-44

# the lower edge: V_c over the whole window, then at phi* alone
CERT_PREC=400 python proof/certify_lower.py
CERT_PREC=1200 python proof/certify_lower.py 1e-90 1e-90

# the first-order (ray-transfer) analysis of the sensitivity
CERT_PREC=400 python analysis/first_order.py

# the lower edge itself, in closed mode: V_c(phi) < V0 <= 9.321315 over the
# whole window (about 10 s; reads the pieces of directions from a stored output)
CERT_V_ABS=1 CERT_CLOSED=1 CERT_PREC=400 \
  CERT_PIECES=proof/certificates/window/sub_-0.05_0.txt \
  python proof/certify_window.py 4.3586e-44 9.0454e-43 9.3203 9.321315

# the cluster, one of its ten speed intervals, in verify mode (about 4 minutes):
# the 64 pieces of directions are read from the stored output, not searched for
CERT_WITNESS=construction/cluster_21.json CERT_PREC=400 CERT_TM_DEGREE=6 \
  CERT_PIECES=proof/certificates/cluster/window.txt \
  python proof/certify_window.py 2.5e-5 9.15e-4 -0.001 0

# the second, independent verification of the ribbon, the window, the lower
# edge and the cluster, in Arb (about a minute), and its negative controls
python proof/verify_arb.py all
python proof/test_verify_arb.py

# cross-check of the ribbon, window, lower edge and cluster at 56 single
# strokes with the Arb certifier (a few seconds)
python proof/crosscheck_arb.py
# containment tests of the Taylor models (about three minutes)
python proof/test_taylor_models.py
```

Each run ends with `CERTIFIED` and exits with code 0, or prints
`NOT CERTIFIED: <reason>` and exits with code 1. (On Windows PowerShell,
set the variable first: `$env:CERT_PREC=1200`.)

## Why exact arithmetic is essential

A thin cut turns any small lateral error into a larger change of
direction. Errors grow by a factor of tens to hundreds per collision,
about 10^39 over the whole chain. A double-precision
simulation (16 digits) therefore carries no information about the true
trajectory after a few collisions. Earlier versions of this project
built the witness in double precision, and that witness turned out
**not** to be a witness of Model M. It is kept, with an explanation, in
[`archive/float_witness/`](archive/float_witness/). The present witness
was built in 80-digit arithmetic and then certified as above.

## Repository map

```
model/          the physics of Model M
  model_sim.py        fast double-precision engine (used for Monte Carlo)
  model_sim_mp.py     the same engine at 80 digits, no numerical nudges
  make_model_sim_mp.py  regenerates model_sim_mp.py from model_sim.py
proof/          the rigorous part
  witness_21.json     the certified layout and stroke
  certify_mpmath.py   certifier 1
  certify_arb.py      certifier 2
  certify_strip.py    the speed-ribbon certificate
  certify_window.py   the window of directions, in centred forms
  certify_miss.py     the certified misses just outside the window
  certify_lower.py    the lower edge of the ribbon in speed
  taylor_models.py    degree-N Taylor models for certify_window.py (CERT_TM_DEGREE)
  test_taylor_models.py  containment tests of the Taylor models
  verify_arb.py       independent verification of the ribbon, window, lower edge and cluster, in Arb
  test_verify_arb.py  negative controls for verify_arb.py
  crosscheck_arb.py   the theorems on the ribbon and the cluster, checked at single strokes in Arb
  certificates/       saved outputs (box_search/, strip/, window/, miss/, lower/, cluster/)
analysis/       first_order.py: the ray-transfer analysis of the sensitivity
construction/   how the witness was found
  witness_bv.py       build-and-verify constructor (grows the chain ball by ball)
  witness_bv_exact.py runs it in the 80-digit engine
  other_chains/       two more 21-ball chains it found (not certified)
  bv_robust_3ball.json  a short chain with a visibly fat success set
  witness_tree.py     tree-shaped clearances: carriers strike a few balls each (open problem P4)
  witness_cluster.py  the cluster variant: children sit 1.5 to 3 mm from their carrier,
                      except a carrier's last child, which may sit up to 0.6 m along its path
  tree_measure.py     replays a tree in the 80-digit engine and brackets its window of directions
  cluster_21.json     the 21-ball cluster whose window is certified in proof/certificates/cluster/
simulation/     how rare is rare: Monte Carlo experiments
  mc_break.py, mc_results.json, mc_sensitivity.json, fit_summary.txt
                      strokes from the opening break
  stored_run_v2.3/    the earlier run of the break (rack 9.75 mm short), kept for the record
  mc_random_layouts.py, random_layout_runs/
                      strokes from random layouts of the 22 balls
figures/        scripts and images
lean/           Lean 4 formalization of Model M and the elementary lemmas (does not verify the certificates)
archive/        superseded approaches, kept for provenance
```

## The model in one paragraph

The table is a 3.569 m × 1.778 m rectangle. It holds 22 balls of radius
26.25 mm and has six pockets: a ball is pocketed when its centre comes
within 55 mm of a pocket point. Between events each ball decelerates at
a constant 0.10 m/s² along its direction of motion. Ball-ball collisions
are frictionless with normal restitution 0.95. A cushion reverses the
normal velocity and scales it by 0.90. There is no spin. A stroke is a
pair `(V0, phi)`. Between events the motion is explicit, so a
trajectory is a finite chain of explicit algebraic maps.

## Rebuild a witness from scratch

```bash
python construction/witness_bv_exact.py 7 my_chain.json   # ~6 minutes
CERT_PREC=1200 python proof/certify_mpmath.py my_chain.json 0 0
```

Seed 7 reproduces `proof/witness_21.json`. Other seeds give other chains,
and some seeds dead-end.

## Reproduce the simulations and figures

```bash
# P(k) from the opening break (one seed, 20260712). The run is resumable: it continues from
# simulation/mc_results.json if that file exists, so delete the file to regenerate the stored run.
python simulation/mc_break.py 30000
python simulation/mc_break.py 1200 sens    # friction x restitution sensitivity grid
python simulation/mc_random_layouts.py 25000 1 run_1.json   # random layouts (seeds 1 to 8 were used)
python figures/make_figures.py             # witness layout + P(k) figure
python figures/make_gif.py                 # the animation above
```

`simulation/mc_results.json`, `mc_sensitivity.json`, `fit_summary.txt`
and `results_table.tex` are a run of 2026-12-22 on the opening
configuration as the paper defines it (pink at `3L/4 = 2.67675` m,
pack behind it), one invocation with one seed. A resumed run now
replays the stream of its seed, so it gives what a single run would.
The counts are those of a binary64 simulation of a sensitive system:
another machine or mathematical library can give slightly different
counts from the same seed, so they are reproducible in distribution.

The earlier run, the one behind the Intelligencer article and release
v2.3, is kept in `simulation/stored_run_v2.3/`. It was made before
2026-11-15, when `opening_rack` had the pink and the whole pack of reds
9.75 mm short of their places (pink at `x = 2.667` m), and its seed
field is the sum of several resumed runs, so it cannot be regenerated.
The two runs agree within sampling error (slopes -0.569 and -0.542 of
log10 P(k) per ball).

**Are random layouts friendlier?** Not in the tail. Each trial places
all 22 balls at random and plays a random stroke. In 200,000 trials,
random layouts beat the break by a factor of two or three for two to
six balls. The best stroke
potted nine balls. Extrapolating the fitted line to all twenty-one
gives about 4 x 10^-12, the same as for the break; the paper attaches
no weight to either number.

## Citation

See [`CITATION.cff`](CITATION.cff). The releases of this repository
are archived on Zenodo; [doi:10.5281/zenodo.23816266](https://doi.org/10.5281/zenodo.23816266)
always opens the latest one, and v2.4 is
[doi:10.5281/zenodo.25536076](https://doi.org/10.5281/zenodo.25536076).
Note that version 1 of the arXiv
preprint (arXiv:2607.12995) describes the earlier double-precision
witness; version 2 describes the certified witness and the theorems
listed above.
