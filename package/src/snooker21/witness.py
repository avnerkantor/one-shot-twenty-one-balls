"""
witness.py -- load, replay and verify the 21-ball witness of the paper.

The witness is the shot recorded in ``data/cluster_21.json``: a cue ball
position, a cue speed and an aiming angle which, under Model M, pocket
all twenty-one object balls in a single stroke.

Nothing here reimplements the dynamics. Everything calls
:mod:`snooker21.model` (IEEE double) or :mod:`snooker21.model_mp`
(mpmath at 80 significant digits), which are the paper's own
simulators, unchanged.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from importlib import resources
from typing import Iterable, Sequence

__all__ = [
    "Shot",
    "Replay",
    "load_witness",
    "replay",
    "verify",
    "scan",
    "trajectories",
]


# --------------------------------------------------------------------------- #
# the shot and its outcome
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Shot:
    """A cue-ball position, a cue speed and an aiming angle, plus a layout."""

    cue: tuple[float, float]
    v0: float
    phi: float
    balls: tuple[tuple[float, float], ...]

    def perturbed(self, *, dv: float = 0.0, dphi: float = 0.0,
                  dx: float = 0.0, dy: float = 0.0) -> "Shot":
        """The same shot with the cue speed, angle or ball position nudged."""
        return Shot(
            cue=(self.cue[0] + dx, self.cue[1] + dy),
            v0=self.v0 + dv,
            phi=self.phi + dphi,
            balls=self.balls,
        )


@dataclass
class Replay:
    """What one run of a shot produced."""

    shot: Shot
    pocketed: list[tuple[float, str, str, float]]
    events: int
    duration: float
    precision: str
    snapshots: list = field(default_factory=list, repr=False)

    @property
    def n_pocketed(self) -> int:
        return len(self.pocketed)

    @property
    def is_clearance(self) -> bool:
        """True when every object ball was pocketed."""
        return self.n_pocketed == len(self.shot.balls)

    def log(self) -> str:
        """The pot order, one line each, as printed in the paper."""
        head = f"{'#':>3}  {'t (s)':>8}  {'ball':<5}  {'pocket':<6}  {'v (m/s)':>8}"
        rows = [
            f"{i:>3}  {t:>8.4f}  {name:<5}  {pocket:<6}  {speed:>8.3f}"
            for i, (t, name, pocket, speed) in enumerate(self.pocketed, start=1)
        ]
        return "\n".join([head, *rows])


# --------------------------------------------------------------------------- #
# loading
# --------------------------------------------------------------------------- #
def load_witness(name: str = "cluster_21.json") -> Shot:
    """The witness shipped with the package, exactly as the paper records it."""
    text = resources.files(__package__).joinpath("data", name).read_text()
    raw = json.loads(text)
    return Shot(
        cue=tuple(raw["cue"]),
        v0=raw["v0"],
        phi=raw["phi"],
        balls=tuple(tuple(b) for b in raw["balls"]),
    )


def witness_metadata(name: str = "cluster_21.json") -> dict:
    """Everything else the witness file records: windows, parents, depths."""
    text = resources.files(__package__).joinpath("data", name).read_text()
    return json.loads(text)


# --------------------------------------------------------------------------- #
# running
# --------------------------------------------------------------------------- #
def _module(precision: str):
    if precision == "double":
        from . import model
        return model
    if precision == "mp":
        from . import model_mp
        return model_mp
    raise ValueError("precision must be 'double' or 'mp'")


def replay(shot: Shot | None = None, *, precision: str = "double",
           snapshots: bool = False, max_events: int = 6000,
           max_time: float = 300.0) -> Replay:
    """Run one shot under Model M and report what was pocketed.

    Parameters
    ----------
    shot:
        The shot to run; the packaged witness when omitted.
    precision:
        ``"double"`` for IEEE arithmetic, ``"mp"`` for mpmath at 80 digits.
    snapshots:
        Also keep the full state after every event, which is what the
        animations and the interactive pages are drawn from.
    """
    shot = shot if shot is not None else load_witness()
    ms = _module(precision)

    balls = [ms.Ball(shot.cue[0], shot.cue[1], "cue")]
    for i, (x, y) in enumerate(shot.balls, start=1):
        balls.append(ms.Ball(x, y, f"b{i}"))
    ms.shoot(balls[0], shot.v0, shot.phi)

    sim = ms.Simulator(balls, record_events=True)
    snaps = []
    if snapshots:
        snaps.append((sim.t, [(b.x, b.y, b.vx, b.vy, b.active) for b in balls]))

    n = 0
    while n < max_events and sim.t < max_time:
        if not any(b.active and b._s >= ms.V_MIN for b in balls):
            break
        if not sim.step():
            break
        if snapshots:
            snaps.append((sim.t, [(b.x, b.y, b.vx, b.vy, b.active) for b in balls]))
        n += 1

    return Replay(
        shot=shot,
        pocketed=[(float(t), name, pocket, float(speed))
                  for t, name, pocket, speed in sim.pocketed],
        events=n,
        duration=float(sim.t),
        precision=precision,
        snapshots=snaps,
    )


def verify(shot: Shot | None = None, *,
           precisions: Sequence[str] = ("double", "mp")) -> dict[str, Replay]:
    """Replay the shot at each precision; the caller checks ``is_clearance``.

    Both runs should agree on the number of events, the pot order and the
    pot times to within the tolerance of the double run.
    """
    shot = shot if shot is not None else load_witness()
    return {p: replay(shot, precision=p) for p in precisions}


# --------------------------------------------------------------------------- #
# the tolerance window
# --------------------------------------------------------------------------- #
def scan(parameter: str, values: Iterable[float], *,
         shot: Shot | None = None, precision: str = "double"
         ) -> list[tuple[float, int]]:
    """How many balls fall for each perturbation of one parameter.

    ``parameter`` is ``"dphi"`` (radians), ``"dv"`` (m/s), ``"dx"`` or
    ``"dy"`` (metres). Returns ``(value, number pocketed)`` pairs.
    """
    if parameter not in ("dphi", "dv", "dx", "dy"):
        raise ValueError("parameter must be one of dphi, dv, dx, dy")
    shot = shot if shot is not None else load_witness()
    out = []
    for value in values:
        r = replay(shot.perturbed(**{parameter: value}), precision=precision)
        out.append((value, r.n_pocketed))
    return out


def intervals(result: Sequence[tuple[float, int]], target: int
              ) -> list[tuple[float, float]]:
    """The maximal runs of consecutive scanned values that reach ``target``.

    The scan is a sample, so an interval it reports is a lower bound on the
    true one, and two samples either side of a gap do not prove a gap.
    """
    runs: list[tuple[float, float]] = []
    start = prev = None
    for value, n in result:
        if n == target:
            if start is None:
                start = value
            prev = value
        elif start is not None:
            runs.append((start, prev))
            start = prev = None
    if start is not None:
        runs.append((start, prev))
    return runs


# --------------------------------------------------------------------------- #
# trajectories, for figures and animation
# --------------------------------------------------------------------------- #
def trajectories(result: Replay, *, fps: int = 60, tail: float = 1.2
                 ) -> dict:
    """Ball centres on a regular grid of times, from the event snapshots.

    Run ``replay(..., snapshots=True)`` first. Between events each ball
    follows the model's own constant-deceleration law, so the samples are
    exact, not interpolated.
    """
    import math

    if not result.snapshots:
        raise ValueError("replay(..., snapshots=True) is needed for trajectories")
    ms = _module(result.precision)
    snaps = result.snapshots
    t_end = (max(t for t, *_ in result.pocketed) + tail) if result.pocketed else result.duration

    def state_at(t):
        k = 0
        for i, (ts, _) in enumerate(snaps):
            if ts <= t + 1e-12:
                k = i
            else:
                break
        ts, st = snaps[k]
        dt = t - ts
        out = []
        for (x, y, vx, vy, active) in st:
            s = math.hypot(float(vx), float(vy))
            x, y = float(x), float(y)
            if active and s >= float(ms.V_MIN) and dt > 0:
                tau = min(dt, s / float(ms.A))
                ux, uy = float(vx) / s, float(vy) / s
                x += float(vx) * tau - 0.5 * float(ms.A) * tau * tau * ux
                y += float(vy) * tau - 0.5 * float(ms.A) * tau * tau * uy
            out.append((x, y, bool(active)))
        return out

    n = int(t_end * fps) + 1
    frames = [{"t": round(i / fps, 6),
               "balls": [[round(x, 6), round(y, 6), a] for x, y, a in state_at(i / fps)]}
              for i in range(n)]
    return {
        "table": {"L": float(ms.L), "W": float(ms.W), "R": float(ms.R),
                  "pocket_radius": float(ms.RHO),
                  "pockets": [[float(x), float(y)] for x, y in ms.POCKETS]},
        "shot": {"cue": list(result.shot.cue), "v0": result.shot.v0,
                 "phi": result.shot.phi},
        "names": ["cue"] + [f"b{i}" for i in range(1, len(result.shot.balls) + 1)],
        "fps": fps,
        "n_frames": n,
        "pocketed": [{"t": t, "ball": name, "pocket": pocket}
                     for t, name, pocket, _ in result.pocketed],
        "frames": frames,
    }
