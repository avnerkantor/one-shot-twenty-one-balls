# snooker21

Reproduce and check the twenty-one ball single-stroke clearance of
*One Shot, Twenty-One Balls*.

The paper proves that in Model M — a rectangular table, identical disks,
constant deceleration, instantaneous frictionless ball-ball collisions
with normal restitution, cushions that reverse the normal component, and
pockets that capture a ball when its centre enters a disk of radius
`RHO` — there is a single stroke that pockets all twenty-one object
balls. The proof is by witness: one cue-ball position, one cue speed and
one aiming angle. This package is that witness, the simulator that
certifies it, and a command that reruns the certification.

It is deliberately small. The two simulators are the paper's own files,
carried over unchanged, so what you install is what produced the
published numbers, and the whole of the dynamics is about three hundred
readable lines.

## Install

```bash
pip install snooker21
```

or, from a checkout:

```bash
pip install -e ".[test]"
```

The only dependency is `mpmath`, for the 80-digit run.

## Check the result in one line

```bash
snooker21 verify --log
```

```
IEEE double
  events      62
  pocketed    21 of 21
  last pot    5.0484 s

mpmath, 80 digits
  events      62
  pocketed    21 of 21
  last pot    5.0484 s

the two precisions agree on the pot order: yes
largest difference in pot time: 1.11e-05 s

  #     t (s)  ball   pocket   v (m/s)
  1    0.1793  b1     M-t        8.256
  2    0.3035  b11    M-b        4.023
  ...
 21    5.0484  b15    M-t        0.605

TOTAL CLEARANCE
```

`--fast` skips the 80-digit run, which takes minutes rather than
seconds. The exit status is 0 for a clearance and 1 otherwise, so the
check drops straight into a continuous-integration job.

## The tolerance window

The clearance is not forced: it survives only a narrow window of aiming
angles, cue speeds and cue-ball positions. `window` maps that window by
sampling.

```bash
snooker21 window dphi --lo -2e-3 --hi 2e-3 --step 5e-6
snooker21 window dy   --lo -3e-3 --hi 3e-3 --step 1e-5
snooker21 window dv   --lo -1.0  --hi 1.0  --step 5e-3
```

Each prints the maximal runs of sampled values that still clear the
table. A sampled interval is a lower bound on the true one, and a gap
between two reported runs is not proof of a gap: refine the step before
reading anything into it.

## Use it from Python

```python
from snooker21 import load_witness, replay, scan, intervals

shot = load_witness()
r = replay(shot)                      # IEEE double
assert r.is_clearance and r.events == 62
print(r.log())

r80 = replay(shot, precision="mp")    # 80 significant digits
assert [n for _, n, _, _ in r.pocketed] == [n for _, n, _, _ in r80.pocketed]

off = replay(shot.perturbed(dphi=5e-3))
print(off.n_pocketed)                 # fewer than 21

samples = scan("dphi", [i * 1e-5 for i in range(-200, 201)])
print(intervals(samples, 21))
```

`replay(..., snapshots=True)` keeps the full state after every event,
and `trajectories(result, fps=60)` turns those into ball centres on a
regular grid of times. Between events each ball follows the model's own
constant-deceleration law, so the samples are exact rather than
interpolated. This is what the animations and the interactive pages are
drawn from:

```bash
snooker21 replay --out trajectories.json --fps 60
```

## What is in the box

| path | what it is |
|---|---|
| `snooker21/model.py` | Model M, event-driven, IEEE double. The paper's `model_sim.py`, unchanged. |
| `snooker21/model_mp.py` | The same algorithm at `mp.dps = 80`, parameters as exact decimals, no post-event separation nudge, so it integrates the definition itself rather than a perturbation of it. The paper's `model_sim_mp.py`, unchanged. |
| `snooker21/data/cluster_21.json` | The witness: cue position, speed, angle, the twenty-one ball positions, the pocket assignment, the collision tree, and the certified angle windows. |
| `snooker21/witness.py` | Loading, replaying, verifying, scanning, exporting trajectories. |
| `snooker21/cli.py` | The `snooker21` command. |

## Why a reader can trust it

- The dynamics is one short file a referee can read in an afternoon, not
  a general physics engine with thousands of lines.
- The result holds in IEEE double and at eighty significant digits, and
  the two agree on the event count and the pot order. Their pot times
  drift apart by at most 1.1e-5 s over the 62 events, four orders of
  magnitude below the gaps between pots, which is the accumulation of
  rounding and of the post-event separation nudge that the double run
  carries and the exact run does not.
- The witness is 62 events, each one collision, cushion bounce or
  capture, printed with its time, so any single step can be checked by
  hand.
- An independent reimplementation in JavaScript reproduces the same 62
  events and the same pot times, which rules out a quirk of one language
  or one arithmetic.
- Breaking it is as easy as checking it: perturb the angle past the
  window and `verify` reports fewer than twenty-one.

## Model M is not snooker

The model has no spin, no sliding phase, no cushion compression, no
pocket jaws and no ball-ball friction. The clearance is a theorem about
Model M, not a claim about a real table, and it would not survive in a
simulator built for realistic play. That restraint is what makes the
statement provable and checkable.

## Tests

```bash
pytest                 # the fast checks
pytest -m slow         # adds the 80-digit run
```

## Citing

See `CITATION.cff`. Cite the archived release, not the main branch, so
that what you cite is what you ran.

## Licence

MIT.
