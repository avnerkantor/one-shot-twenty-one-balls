"""
Command line interface: ``snooker21 verify``, ``window``, ``replay``, ``info``.

Every command prints what it computed and nothing else, so its output can
go straight into a log, a table or a diff.
"""

from __future__ import annotations

import argparse
import json
import sys

from . import __version__
from .witness import (
    intervals,
    load_witness,
    replay,
    scan,
    trajectories,
    verify,
    witness_metadata,
)


def _cmd_verify(args) -> int:
    shot = load_witness(args.witness)
    precisions = ("double",) if args.fast else ("double", "mp")
    runs = verify(shot, precisions=precisions)

    ok = True
    for name, r in runs.items():
        label = "IEEE double" if name == "double" else "mpmath, 80 digits"
        print(f"\n{label}")
        print(f"  events      {r.events}")
        print(f"  pocketed    {r.n_pocketed} of {len(shot.balls)}")
        print(f"  last pot    {max(t for t, *_ in r.pocketed):.4f} s"
              if r.pocketed else "  last pot    none")
        ok = ok and r.is_clearance

    if len(runs) == 2:
        a, b = runs["double"], runs["mp"]
        same_order = [n for _, n, _, _ in a.pocketed] == [n for _, n, _, _ in b.pocketed]
        gap = max((abs(x[0] - y[0]) for x, y in zip(a.pocketed, b.pocketed)), default=0.0)
        print("\nthe two precisions agree on the pot order: "
              f"{'yes' if same_order else 'NO'}")
        print(f"largest difference in pot time: {gap:.2e} s")
        ok = ok and same_order

    if args.log:
        print("\n" + runs["double"].log())

    print("\nTOTAL CLEARANCE" if ok else "\nNOT a total clearance")
    return 0 if ok else 1


def _cmd_window(args) -> int:
    shot = load_witness(args.witness)
    lo, hi, step = args.lo, args.hi, args.step
    values, v = [], lo
    while v <= hi + 1e-15:
        values.append(v)
        v += step
    result = scan(args.parameter, values, shot=shot, precision=args.precision)
    target = len(shot.balls)

    if args.table:
        for value, n in result:
            print(f"{value:+.6g}\t{n}")
    runs = intervals(result, target)
    print(f"\n{args.parameter}: {len(values)} samples from {lo:+.6g} to {hi:+.6g}, "
          f"step {step:.6g}, {args.precision}")
    if not runs:
        print("no sampled value clears all balls")
    for a, b in runs:
        print(f"  all {target} pocketed from {a:+.6g} to {b:+.6g}  "
              f"(width {b - a:.6g})")
    print("Sampled, so each interval is a lower bound and a gap between two "
          "of them is not proof of a gap.")
    return 0


def _cmd_replay(args) -> int:
    shot = load_witness(args.witness)
    r = replay(shot, precision=args.precision, snapshots=bool(args.out))
    print(r.log())
    print(f"\n{r.events} events, {r.n_pocketed} pocketed, "
          f"{r.duration:.3f} s of table time, {r.precision}")
    if args.out:
        data = trajectories(r, fps=args.fps)
        with open(args.out, "w") as fh:
            json.dump(data, fh)
        print(f"wrote {data['n_frames']} frames at {args.fps} fps to {args.out}")
    return 0


def _cmd_info(args) -> int:
    from . import model
    meta = witness_metadata(args.witness)
    print(f"snooker21 {__version__}")
    print("\nModel M")
    for key in ("L", "W", "R", "A", "E_BALL", "E_CUSH", "RHO", "V_MIN"):
        print(f"  {key:<8} {getattr(model, key)}")
    print("\nwitness")
    print(f"  balls          {meta['n']}")
    print(f"  cue            {meta['cue'][0]:.12f}, {meta['cue'][1]:.12f}")
    print(f"  v0             {meta['v0']}")
    print(f"  phi            {meta['phi']:.17g}")
    for key in ("window_double", "window_mp"):
        if key in meta:
            lo, hi = meta[key]
            print(f"  {key:<14} [{lo:.6e}, {hi:.6e}]")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="snooker21",
        description="Replay and check the 21-ball single-stroke clearance of "
                    "'One Shot, Twenty-One Balls' under Model M.")
    p.add_argument("--version", action="version", version=f"snooker21 {__version__}")
    p.add_argument("-w", "--witness", default="cluster_21.json",
                   help="witness file shipped with the package")
    sub = p.add_subparsers(dest="command", required=True)

    v = sub.add_parser("verify", help="replay the witness in both precisions")
    v.add_argument("--fast", action="store_true",
                   help="skip the 80-digit run (seconds instead of minutes)")
    v.add_argument("--log", action="store_true", help="also print the pot order")
    v.set_defaults(func=_cmd_verify)

    w = sub.add_parser("window", help="scan a tolerance window")
    w.add_argument("parameter", choices=["dphi", "dv", "dx", "dy"])
    w.add_argument("--lo", type=float, required=True)
    w.add_argument("--hi", type=float, required=True)
    w.add_argument("--step", type=float, required=True)
    w.add_argument("--precision", choices=["double", "mp"], default="double")
    w.add_argument("--table", action="store_true",
                   help="print every sample as value and count, tab separated")
    w.set_defaults(func=_cmd_window)

    r = sub.add_parser("replay", help="print the pot order, optionally export frames")
    r.add_argument("--precision", choices=["double", "mp"], default="double")
    r.add_argument("--out", help="write ball positions per frame to this JSON file")
    r.add_argument("--fps", type=int, default=60)
    r.set_defaults(func=_cmd_replay)

    i = sub.add_parser("info", help="model constants and witness metadata")
    i.set_defaults(func=_cmd_info)
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
