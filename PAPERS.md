# What each paper rests on

Two papers come out of this repository. They share one model, one
simulator and one set of certificates. This file says which files each
one depends on, so a reader arriving from either knows where to look.

Cite a tag, not the main branch: the main branch moves. Release v2.2 is
archived at https://doi.org/10.5281/zenodo.24246108 and is what the
technical paper's data availability statement names.

## One Shot, Twenty-One Balls (The Mathematical Intelligencer)

The essay. One witness, the chain `c*`, in which the cue ball strikes
all twenty-one object balls itself.

| what | where |
|---|---|
| the witness | `proof/witness_21.json` |
| the certificates | `proof/certificates/mpmath_point.txt`, `arb_point.txt`, `*_box1e-90.txt`, `box_search/` |
| the certifiers | `proof/certify_mpmath.py`, `proof/certify_arb.py` |
| Figure 1 | `figures/witness_layout.pdf` |
| Figure 2 | `figures/pk_decay.pdf`, from `simulation/mc_break.py` (the run in `simulation/stored_run_v2.3/`) |
| the rarity estimate | `simulation/mc_break.py`, `simulation/stored_run_v2.3/mc_results.json`, `mc_sensitivity.json` there |
| an independent replay | `animation/witness21_run.json` |

**Reading the witness file.** The paper states the requirement twice:
after Theorem A, "since X is so thin, the stroke and configuration must
be read as exact binary64 numbers", and in Section 9, where the
double-precision layout of the first preprint is shown not to be a
witness at all. This note only adds the Python form of the trap. The
coordinates are IEEE doubles and must be read as the exact rationals
those doubles denote. `mpmath.mpf(x)` on the float `x` that `json.load`
returns converts exactly and is correct. `mpmath.mpf(repr(x))` and
`mpmath.mpf(str(x))` are not: they give the decimal, which differs from
the double by about `3.6e-16`, thirteen orders of magnitude beyond the
window of `9.48e-43`. The chain then pockets nine balls instead of
twenty-one, at any working precision, 80 digits or 400.

**Ball numbering.** In `cluster_21.json` the `parents` and `pockets`
arrays name balls from zero (`b0` ... `b20`), while Table 2 of the
technical paper numbers them from one. Ball 3 of the table is `b2` of
the file. The `snooker21` package names them `b1` ... `b21`, matching
the table, not the file's `parents` field.

**The interactive page cannot show this witness.** `web/` runs in
double precision in the browser, which this witness needs forty digits
past. The page shows the cluster `c_o` instead.

## A technical companion (not yet submitted; arXiv)

Everything above, and in addition the second configuration, the cluster
`c_o`, whose window of directions is thirty-nine orders of magnitude
wider.

| what | where |
|---|---|
| the configuration | `construction/cluster_21.json` |
| the search that found it | `construction/witness_cluster.py` |
| the certificates | `proof/certificates/cluster/` |
| the Taylor-model certifier | `proof/taylor_models.py`, `proof/certify_window.py` |
| the figure | `figures/cluster_layout.pdf` |
| the reproducibility package | `package/` (`snooker21`) |
| the interactive pages | `web/` |
| the films | `animation/` |

`c_o` replays in ordinary double arithmetic, which is why the package,
the web pages and the films all use it.

## The package

`package/` is `snooker21`, installable, with `snooker21 verify`
replaying the cluster witness in IEEE double and at eighty digits and
reporting whether all twenty-one drop. It carries `model/model_sim.py`
and `model/model_sim_mp.py` unchanged, as copies. If you edit the
originals, copy them across again.

## The films and the pages

`animation/` holds the render scripts and two films of `c_o`: one in
real time, one in variable slow motion with the near misses ringed.
`web/` holds a three-dimensional page and a two-dimensional one, both
running Model M ported to JavaScript; that port reproduces the Python
event for event on `c_o`.
