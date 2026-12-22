#!/usr/bin/env python3
"""
verify_arb.py -- a second, independent verification of Theorems B to E.

The certificates of the ribbon, the window of directions, the lower edge
and the cluster are produced by certify_strip.py, certify_window.py,
certify_miss.py and certify_lower.py, one family of programs built on
mpmath. This program verifies the same statements again. It was written
from the statements of the paper (the skeleton criterion, the lemma on
the skeleton of a direction, the speed-scaling lemma), it imports none
of those programs, and it uses Arb ball arithmetic (python-flint). The
only thing it takes from the first family is the list of pieces of
directions, read from the stored outputs as exact dyadic numbers and
checked here to be contiguous and to cover the window; a piece is data,
and nothing is believed about it.

The reductions differ from those of the first family throughout.

  enclosures   Taylor models in the direction, of any degree, with the
               reciprocal and the square root enclosed a posteriori: a
               polynomial candidate S is computed, and the error is
               bounded from the defect (1 - q S for 1/q, q - S^2 for
               sqrt q). No Lagrange remainder is used.
  first event  a piece is checked as a set: both of its ends lie
               strictly inside the cushion rectangle (an end on its
               designated cushion line excepted), and its distance to
               every pocket point exceeds rho (the designated pocket
               excepted, which it enters at the first root). No
               distances to competitors are compared.
  speeds       from the speed-scaling lemma: the squared speed at the
               start of a piece is alpha V0^2 - beta, with alpha and
               beta Taylor models in the direction.
  pairs        first by geometry alone, for all speeds at once: a
               separating axis between the two pieces, evaluated in
               Taylor models. Only pairs whose paths really come within
               2R are timed, by bisection of the arc length of one ball.
  speed range  bisected adaptively by the program; no list of speed
               intervals is taken from anywhere.
  cue ball     followed after its last collision through every cushion
               contact to rest, each step decided strictly, so that the
               evolution is defined to its end.

The plan of events (which ball meets what, in which order per ball) is
proposed by certify_arb.py at the stored stroke. It is a proposal only.

usage
  python proof/verify_arb.py all                 every statement below
  python proof/verify_arb.py ribbon              Theorem B
  python proof/verify_arb.py window              Theorems C(i), D(ii)
  python proof/verify_arb.py miss                Theorem C(ii)
  python proof/verify_arb.py vc                  Theorem D(i)
  python proof/verify_arb.py edge                Theorem D(iii)
  python proof/verify_arb.py closed              Theorem D(iv)
  python proof/verify_arb.py cluster             Theorem E
"""
import argparse
import json
import math
import os
import re
import sys
import time
from fractions import Fraction

from flint import arb, ctx, fmpq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)


class Fail(Exception):
    """Undecided: the enclosures are too wide, or a condition fails."""


class Split(Fail):
    """Undecided for this range of speeds; a narrower range may decide."""


class Miss(Exception):
    """Proof that the designated end of a piece is not its first event."""


def Q(x):
    """Ball enclosing the rational x (a Fraction, an int or a decimal string)."""
    f = Fraction(x)
    return arb(fmpq(f.numerator, f.denominator))


def pos(x):
    return bool(x > 0)


def neg(x):
    return bool(x < 0)


ZERO = arb(0)
UNIT = arb(0, 1)                      # the ball [-1, 1]
CONST = {}


def set_constants():
    C = CONST
    C["L"], C["W"], C["R"] = Q("3.569"), Q("1.778"), Q("0.02625")
    C["A"], C["E"], C["EC"], C["RHO"] = Q("0.10"), Q("0.95"), Q("0.90"), Q("0.055")
    L, W, R = C["L"], C["W"], C["R"]
    C["POCKETS"] = {"C-bl": (ZERO, ZERO), "C-br": (L, ZERO), "C-tl": (ZERO, W),
                    "C-tr": (L, W), "M-b": (L / 2, ZERO), "M-t": (L / 2, W)}
    # name: (axis, value of the cushion line, sign of the motion toward it)
    C["WALLS"] = {"left": (0, R, -1), "right": (0, L - R, 1),
                  "bottom": (1, R, -1), "top": (1, W - R, 1)}


# ------------------------------------------------------------ Taylor models
class TM:
    """q(phi) = sum_k a_k t^k + r for some a_k in c[k] and r in the ball
    self.r, for every t = phi - phic with |t| <= h."""
    __slots__ = ("c", "r")
    N = 1
    T = ZERO                          # the ball [-h, h]
    TN1 = ZERO                        # a ball containing t^(N+1)
    HREM = ZERO                       # h^(N+1)/(N+1)!, an upper bound

    @classmethod
    def set_piece(cls, h, N):
        cls.N = N
        cls.T = UNIT * h
        hp = (h ** (N + 1)).upper()
        cls.TN1 = UNIT * hp
        cls.HREM = (hp / math.factorial(N + 1)).upper()

    def __init__(self, c, r=ZERO):
        self.c, self.r = c, r

    @staticmethod
    def const(x):
        return TM([x] + [ZERO] * TM.N)

    @staticmethod
    def bound(coeffs):
        """Ball containing sum_k coeffs[k] t^k for |t| <= h."""
        acc = coeffs[-1]
        for k in range(len(coeffs) - 2, -1, -1):
            acc = coeffs[k] + acc * TM.T
        return acc

    def prng(self):
        return TM.bound(self.c)

    def rng(self):
        return TM.bound(self.c) + self.r

    def __neg__(self):
        return TM([-x for x in self.c], -self.r)

    def __add__(self, o):
        if isinstance(o, TM):
            return TM([x + y for x, y in zip(self.c, o.c)], self.r + o.r)
        return TM([self.c[0] + o] + self.c[1:], self.r)

    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, TM):
            return TM([x - y for x, y in zip(self.c, o.c)], self.r - o.r)
        return TM([self.c[0] - o] + self.c[1:], self.r)

    def __rsub__(self, o):
        return (-self) + o

    @staticmethod
    def full(a, b):
        """All 2N+1 coefficients of the product of two coefficient lists."""
        out = [ZERO] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x.is_zero():
                continue
            for j, y in enumerate(b):
                out[i + j] += x * y
        return out

    def __mul__(self, o):
        if not isinstance(o, TM):
            return TM([x * o for x in self.c], self.r * o)
        N = TM.N
        p = TM.full(self.c, o.c)
        rem = TM.bound(p[N + 1:]) * TM.TN1 if N else ZERO
        if not self.r.is_zero():
            rem += self.r * o.prng()
        if not o.r.is_zero():
            rem += o.r * self.prng() + self.r * o.r
        return TM(p[:N + 1], rem)

    __rmul__ = __mul__

    def inv(self):
        """1/q. A polynomial candidate I is formed by the power series
        recurrence; then 1/q - I = (1 - q I)/q, and 1 - q I = (1 - P I) - r I
        is bounded over the piece."""
        X = self.rng()
        if not (pos(X) or neg(X)):
            raise Fail("reciprocal of a model whose range contains zero")
        c, N = self.c, TM.N
        I = [1 / c[0]]
        for k in range(1, N + 1):
            I.append(-sum((c[j] * I[k - j] for j in range(1, k + 1)), ZERO) / c[0])
        D = [-x for x in TM.full(c, I)]
        D[0] = 1 + D[0]
        return TM(I, (TM.bound(D) - self.r * TM.bound(I)) / X)

    def sqrt(self):
        """sqrt q. A polynomial candidate S is formed by the power series
        recurrence; then sqrt q - S = (q - S^2)/(sqrt q + S), and
        q - S^2 = (P - S^2) + r is bounded over the piece."""
        X = self.rng()
        if not pos(X) or not pos(self.c[0]):
            raise Fail("square root of a model whose range is not positive")
        c, N = self.c, TM.N
        S = [c[0].sqrt()]
        for k in range(1, N + 1):
            S.append((c[k] - sum((S[j] * S[k - j] for j in range(1, k)), ZERO)) / (2 * S[0]))
        D = [-x for x in TM.full(S, S)]
        for k in range(N + 1):
            D[k] = c[k] + D[k]
        den = X.sqrt() + TM.bound(S)
        if not pos(den):
            raise Fail("square root: candidate not positive")
        return TM(S, (TM.bound(D) + self.r) / den)

    def __truediv__(self, o):
        if isinstance(o, TM):
            return self * o.inv()
        return self * (1 / o)

    @staticmethod
    def cos_sin(phic):
        """Models of cos(phic + t) and sin(phic + t): Taylor's formula at
        the point phic, all derivatives being bounded by 1."""
        c, s = phic.cos(), phic.sin()
        cyc_c, cyc_s = [c, -s, -c, s], [s, c, -s, -c]
        ac = [cyc_c[k % 4] / math.factorial(k) for k in range(TM.N + 1)]
        as_ = [cyc_s[k % 4] / math.factorial(k) for k in range(TM.N + 1)]
        rem = UNIT * TM.HREM
        return TM(ac, rem), TM(as_, rem)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def vrng(v):
    return (v[0].rng(), v[1].rng())


# ------------------------------------------------------------------ pieces
class Piece:
    """A ball at rest at A, or moving from A along the unit vector u over
    the arc length s to B. Geometry in Taylor models of the direction.
    On a moving piece the squared speed at arc length x is
    al V0^2 - be - 2 a x (speed-scaling lemma)."""
    __slots__ = ("ball", "kind", "A", "u", "s", "B", "e0", "e1", "end", "target",
                 "start_wall", "al", "be", "be1", "tail",
                 # filled by the timing pass, for one range of speeds
                 "t0", "t1", "v0", "v0sq", "v1sq", "smax", "stops")

    def __init__(self, ball, kind, A, e0):
        self.ball, self.kind, self.A, self.e0 = ball, kind, A, e0
        self.u = self.s = self.B = self.e1 = self.end = self.target = None
        self.start_wall = self.al = self.be = self.be1 = None
        self.tail = False
        self.t0 = self.t1 = self.v0 = self.v0sq = self.v1sq = self.smax = None
        self.stops = False


def inside_checks(pc, miss_ok=False):
    """The moving piece pc, as a set, before its end: strictly inside the
    rectangle of the cushion lines and at distance more than rho from
    every pocket point (its designated pocket excepted). Raises Miss when
    the end provably lies beyond a cushion line, so that the ball met
    that line, moving toward it, before the designated end."""
    C = CONST
    A, B, u = pc.A, pc.B, pc.u
    for name, (ax, val, sgn) in C["WALLS"].items():
        da = (A[ax] - val).rng() * (-sgn)          # > 0: strictly inside
        db = (B[ax] - val).rng() * (-sgn)
        if pc.start_wall == name:
            # starts on this line (exactly) and must move inward
            if not pos(u[ax].rng() * (-sgn)):
                raise Fail(f"{pc.ball}: does not leave the cushion {name}")
        elif not pos(da):
            raise Fail(f"{pc.ball}: start not inside the cushion line {name}")
        if pc.end == "wall" and pc.target == name:
            continue                               # ends on this line, by construction
        if not pos(db):
            if neg(db) and miss_ok:
                raise Miss(f"{pc.ball} reaches the cushion line {name} before "
                           f"{pc.end} {pc.target} (the end of the piece lies "
                           f"beyond the line by at least {float((-db).lower()):.3e} m)")
            raise Fail(f"{pc.ball}: cushion {name} not excluded before {pc.end} {pc.target}")
    rho2 = C["RHO"] ** 2
    for name, Pk in C["POCKETS"].items():
        if pc.end == "pocket" and pc.target == name:
            continue
        d = (pc.A[0] - Pk[0], pc.A[1] - Pk[1])
        b = dot(d, u)
        c0 = dot(d, d)
        if pos((c0 - b * b).rng() - rho2):
            continue                               # the whole line misses the disk
        if pos(b.rng()):                           # moving away: nearest at the start
            if pos(c0.rng() - rho2):
                continue
        elif neg((b + pc.s).rng()):                # nearest approach beyond the end
            e = (B[0] - Pk[0], B[1] - Pk[1])
            if pos(dot(e, e).rng() - rho2):
                continue
        raise Fail(f"{pc.ball}: pocket {name} not excluded before {pc.end} {pc.target}")


def first_root(A, u, Qp, rad, what, miss_ok):
    """Arc length of the first point of the ray A + x u at distance rad
    from Qp, a simple root. Raises Miss if the ray provably has none."""
    d = sub(A, Qp)
    b = dot(d, u)
    c = dot(d, d) - rad * rad
    if not pos(c.rng()):
        raise Fail(f"{what}: start not outside the contact circle")
    disc = b * b - c
    if miss_ok and (pos(b.rng()) or neg(disc.rng())):
        raise Miss(f"{what}: the ray never reaches it")
    if not neg(b.rng()):
        raise Fail(f"{what}: approach undecided")
    if not pos(disc.rng()):
        raise Fail(f"{what}: tangency not excluded")
    return -b - disc.sqrt()


def reflect(u, ax):
    C = CONST
    ux, uy = u
    if ax == 0:
        ux = ux * (-C["EC"])
    else:
        uy = uy * (-C["EC"])
    f2 = ux * ux + uy * uy
    f = f2.sqrt()
    return (ux / f, uy / f), f2


class Geometry:
    """The skeleton of a piece of directions, for all speeds."""

    def __init__(self, data, plan, phic, h, N, miss_ok=False):
        C = CONST
        TM.set_piece(h, N)
        self.data, self.plan = data, plan
        names = ["cue"] + [f"b{i}" for i in range(len(data["balls"]))]
        pts = [data["cue"]] + data["balls"]
        self.names = names
        self.pieces = {nm: [] for nm in names}
        cur = {}
        for nm, p in zip(names, pts):
            pc = Piece(nm, "rest", (TM.const(arb(float(p[0]))), TM.const(arb(float(p[1])))), 0)
            self.pieces[nm].append(pc)
            cur[nm] = pc
        cue = cur["cue"]
        cue.kind = "move"
        cue.u = TM.cos_sin(phic)
        cue.al, cue.be = TM.const(arb(1)), TM.const(ZERO)
        last_cue_bb = max(i for i, ev in enumerate(plan) if ev[0] == "bb" and "cue" in ev[1:])
        self.tail_plan = [ev[2] for i, ev in enumerate(plan)
                          if i > last_cue_bb and ev[1] == "cue" and ev[0] == "wall"]
        self.same_start, self.designed, self.potted = [], [], {}
        R2 = 2 * C["R"]
        for idx, ev in enumerate(plan, start=1):
            kind = ev[0]
            if idx - 1 > last_cue_bb and ev[1] == "cue":
                if kind == "pocket":
                    raise Fail("the plan pockets the cue ball")
                continue                           # free motion of the cue ball: see tail()
            if kind == "bb":
                a_, b_ = ev[1], ev[2]
                mover, rest = (a_, b_) if cur[a_].kind == "move" else (b_, a_)
                pm, pr = cur[mover], cur[rest]
                if pm.kind != "move" or pr.kind != "rest":
                    raise Fail(f"event {idx}: not a moving ball onto a resting one")
                pm.end, pm.target, pm.e1 = "bb", rest, idx
                pm.s = first_root(pm.A, pm.u, pr.A, R2, f"event {idx}: {mover} onto {rest}", miss_ok)
                pm.B = (pm.A[0] + pm.s * pm.u[0], pm.A[1] + pm.s * pm.u[1])
                inside_checks(pm, miss_ok)
                pm.be1 = pm.be + pm.s * (2 * C["A"])
                pr.e1 = idx
                self.designed.append((pm, pr))
                n = ((pr.A[0] - pm.B[0]) / R2, (pr.A[1] - pm.B[1]) / R2)
                un = dot(pm.u, n)
                if not pos(un.rng()):
                    raise Fail(f"event {idx}: not approaching")
                k = un * ((1 + C["E"]) / 2)
                w = (pm.u[0] - k * n[0], pm.u[1] - k * n[1])
                f2 = dot(w, w)
                f = f2.sqrt()
                nm_ = Piece(mover, "move", pm.B, idx)
                nm_.u = (w[0] / f, w[1] / f)
                nm_.al, nm_.be = f2 * pm.al, f2 * pm.be1
                nr = Piece(rest, "move", pr.A, idx)
                nr.u = n
                k2 = k * k
                nr.al, nr.be = k2 * pm.al, k2 * pm.be1
                self.pieces[mover].append(nm_)
                self.pieces[rest].append(nr)
                cur[mover], cur[rest] = nm_, nr
                self.same_start.append((nm_, nr))
            elif kind == "wall":
                pc = cur[ev[1]]
                np_ = self.to_wall(pc, ev[2], idx, miss_ok)
                self.pieces[pc.ball].append(np_)
                cur[pc.ball] = np_
            elif kind == "pocket":
                pc = cur[ev[1]]
                pc.end, pc.target, pc.e1 = "pocket", ev[2], idx
                pc.s = first_root(pc.A, pc.u, C["POCKETS"][ev[2]], C["RHO"],
                                  f"event {idx}: {pc.ball} into {ev[2]}", miss_ok)
                pc.B = (pc.A[0] + pc.s * pc.u[0], pc.A[1] + pc.s * pc.u[1])
                inside_checks(pc, miss_ok)
                pc.be1 = pc.be + pc.s * (2 * C["A"])
                self.potted[pc.ball] = pc
                cur[pc.ball] = None
        if set(self.potted) != set(names[1:]):
            raise Fail("the plan does not pocket every object ball")
        self.cue_last = cur["cue"]                 # the piece after the last collision
        self.cue_last.tail = True
        self.tail_pieces = [self.cue_last]
        self.tail_walls = []
        self.gcache = {}

    def to_wall(self, pc, name, tag, miss_ok=False):
        C = CONST
        ax, val, sgn = C["WALLS"][name]
        if not pos(pc.u[ax].rng() * sgn):
            raise Fail(f"{pc.ball}: not moving toward the cushion {name}")
        pc.end, pc.target, pc.e1 = "wall", name, tag
        pc.s = (val - pc.A[ax]) / pc.u[ax]
        if not pos(pc.s.rng()):
            raise Fail(f"{pc.ball}: cushion {name} not ahead")
        B = [pc.A[0] + pc.s * pc.u[0], pc.A[1] + pc.s * pc.u[1]]
        B[ax] = TM.const(val)                      # exactly on the line
        pc.B = tuple(B)
        inside_checks(pc, miss_ok)
        pc.be1 = pc.be + pc.s * (2 * C["A"])
        np_ = Piece(pc.ball, "move", pc.B, tag)
        np_.u, f2 = reflect(pc.u, ax)
        np_.start_wall = name
        np_.al, np_.be = f2 * pc.al, f2 * pc.be1
        return np_

    def tail(self, k):
        """The k-th piece of the free motion of the cue ball, extended to
        the cushion line it would meet next. The geometry does not depend
        on the speed; where the cue ball stops does."""
        while len(self.tail_pieces) <= k + 1:
            pc = self.tail_pieces[-1]
            if pc.end is None:
                # choose the cushion by a floating-point guess; inside_checks proves it
                best = None
                for name, (ax, val, sgn) in CONST["WALLS"].items():
                    ua = float(pc.u[ax].c[0].mid())
                    if ua * sgn <= 0:
                        continue
                    d = (float(val.mid()) - float(pc.A[ax].c[0].mid())) / ua
                    if d > 0 and (best is None or d < best[0]):
                        best = (d, name)
                if best is None:
                    raise Fail("cue ball: no cushion ahead")
                np_ = self.to_wall(pc, best[1], ("tail", len(self.tail_pieces)))
                np_.tail = True
                self.tail_walls.append(best[1])
                self.tail_pieces.append(np_)
        return self.tail_pieces[k]


# ------------------------------------------------------------------ timing
def clip_sqrt(x, closed):
    """sqrt of a squared speed. In closed mode the speeds of the range
    below the critical speed of their direction are not strokes of the
    statement, and for the others every squared speed is positive by the
    speed-scaling lemma; so the negative part of the ball is discarded."""
    if pos(x):
        return x.sqrt()
    if not closed:
        raise Split("a ball may stop before the end of its piece")
    hi = x.upper()
    if not pos(hi):
        raise Fail("closed mode: no stroke of this range follows the skeleton")
    return ZERO.union(hi.sqrt())


def set_times(G, V, closed=False):
    """Speeds and time windows of all pieces for the ball V of speeds.
    Returns the list of pieces alive for these speeds (with the tail of
    the cue ball, followed to rest) and the time by which every object
    ball is pocketed."""
    C = CONST
    a = C["A"]
    V2 = V * V
    out = []
    t_ev = {0: ZERO}
    minpot = None

    def kin(pc):
        pc.v0sq = (pc.al * V2 - pc.be).rng()
        pc.v0 = clip_sqrt(pc.v0sq, closed)
        if not pos(pc.v0):
            raise Split("a piece may start at speed zero")

    for idx in range(1, len(G.plan) + 1):
        for nm in G.names:
            for pc in G.pieces[nm]:
                if pc.e1 != idx or pc.kind != "move" or (pc.tail and pc.end is None):
                    continue
                pc.t0 = t_ev[pc.e0]
                kin(pc)
                pc.v1sq = (pc.al * V2 - pc.be1).rng()
                v1 = clip_sqrt(pc.v1sq, closed)
                pc.smax = pc.s.rng().upper()
                pc.t1 = pc.t0 + 2 * pc.s.rng() / (pc.v0 + v1)
                pc.stops = False
                t_ev[idx] = pc.t1
                if pc.end == "pocket":
                    lo_v = pc.v1sq.lower() if pos(pc.v1sq) else ZERO
                    minpot = lo_v if minpot is None or bool(lo_v < minpot) else minpot
    for nm in G.names:
        for pc in G.pieces[nm]:
            if pc.kind == "rest":
                pc.t0, pc.t1 = ZERO, t_ev[pc.e1]
                out.append(pc)
            elif not pc.tail:
                out.append(pc)
            elif pc.end is not None and isinstance(pc.e1, int):
                out.append(pc)
    t_end = None
    for pc in G.potted.values():
        t_end = pc.t1 if t_end is None else t_end.union(pc.t1)
    t_end_hi = t_end.upper()
    # the free motion of the cue ball, to rest
    k = G.tail_pieces.index(G.cue_last)
    n_walls = 0
    rest = None
    free = ZERO                                    # length of the free motion
    while True:
        pc = G.tail(k)
        pc.t0 = t_ev[pc.e0]
        kin(pc)
        stop_s = pc.v0sq / (2 * a)
        srng = pc.s.rng()
        if bool(stop_s < srng):                    # comes to rest on this piece
            pc.stops = True
            pc.smax = stop_s.upper()
            free = (free + pc.smax).upper()
            pc.t1 = pc.t0 + pc.v0 / a
            out.append(pc)
            rest = Piece("cue", "rest", None, ("rest",))
            rest.A = (pc.A[0] + pc.u[0] * stop_s, pc.A[1] + pc.u[1] * stop_s)
            rest.t0, rest.t1 = pc.t1, None         # for ever
            out.append(rest)
            break
        if not bool(stop_s > srng):
            raise Split("the cue ball may stop exactly on a cushion line")
        pc.stops = False
        pc.v1sq = pc.v0sq - 2 * a * srng
        pc.smax = srng.upper()
        free = (free + pc.smax).upper()
        pc.t1 = pc.t0 + 2 * srng / (pc.v0 + clip_sqrt(pc.v1sq, False))
        t_ev[pc.e1] = pc.t1
        out.append(pc)
        n_walls += 1
        k += 1
        if k > 400:
            raise Fail("cue ball: too many cushion contacts")
    # the event list: the cue ball's planned cushion contacts, and no other,
    # come before the last pocketing
    walls = G.tail_walls[:n_walls]
    npl = len(G.tail_plan)
    if walls[:npl] != G.tail_plan:
        raise Fail("the cue ball's cushion contacts differ from the plan")
    t_last_lo = max((pc.t1.lower() for pc in G.potted.values()), key=float)
    k0 = G.tail_pieces.index(G.cue_last)
    if npl and not bool(G.tail_pieces[k0 + npl - 1].t1.upper() < t_last_lo):
        raise Split("a planned cushion contact of the cue ball may come after the last pocketing")
    nxt = G.tail_pieces[k0 + npl]
    if not nxt.stops and not bool(nxt.t1.lower() > t_end_hi):
        raise Split("the cue ball may meet a further cushion before the last pocketing")
    info = {"t_end": t_end_hi, "tail_walls": n_walls, "minpot": minpot,
            "planned_tail_walls": npl, "free": free}
    return out, info


def t_at(pc, x, upper):
    """A bound for the time at which the ball of the moving piece pc is at
    arc length x: a lower bound, or (upper=True) an upper bound."""
    a = CONST["A"]
    w = pc.v0sq - 2 * a * x
    if pos(w) and pos(pc.v0sq):
        t = pc.t0 + 2 * x / (pc.v0 + w.sqrt())
        return t.upper() if upper else t.lower()
    if upper:
        return (pc.t0 + pc.v0 / a).upper()         # it has stopped by then
    return (pc.t0 + x / pc.v0).lower()             # never faster than v0


def arc_range(pc, ta, tb):
    """Arc lengths at which the ball of the moving piece pc can be during
    the times [ta, tb] (None if it is not on the piece then). The arc
    length v0 d - a d^2/2 increases with d and with v0 up to the stop."""
    a = CONST["A"]
    v_lo, v_hi = pc.v0.lower(), pc.v0.upper()
    if not pos(v_lo):
        v_lo = ZERO
    d_lo = (ta - pc.t0.upper()).lower()
    if not pos(d_lo):
        d_lo = ZERO
    cap = (v_lo / a).lower()
    if not bool(d_lo < cap):
        d_lo = cap
    x_lo = (v_lo * d_lo - a * d_lo * d_lo / 2).lower()
    if not pos(x_lo):
        x_lo = ZERO
    d_hi = (tb - pc.t0.lower()).upper()
    if neg(d_hi):
        return None                                # it is not yet on the piece
    if not pos(d_hi):
        d_hi = (d_hi.union(ZERO)).upper()
    if bool(d_hi < (v_hi / a).lower()):
        x_hi = (v_hi * d_hi - a * d_hi * d_hi / 2).upper()
    else:
        x_hi = (v_hi * v_hi / (2 * a)).upper()
    if bool(x_hi > pc.smax):
        x_hi = pc.smax
    if bool(x_lo > x_hi):
        return None                                # it has left the piece
    return x_lo, x_hi


def separated_geometry(G, pa, pb):
    """True if the two pieces, as sets, are more than 2R apart for every
    direction of the piece of directions: a separating axis, guessed in
    floating point from the nearest points of the two segments and then
    checked in Taylor models at the four pairs of ends."""
    key = (id(pa), id(pb))
    if key in G.gcache:
        return G.gcache[key]

    def ends(pc):
        if pc.kind == "rest":
            return [pc.A]
        return [pc.A, pc.B]

    def fl(P):
        return (float(P[0].c[0].mid()), float(P[1].c[0].mid()))
    ea, eb = ends(pa), ends(pb)
    fa, fb = [fl(P) for P in ea], [fl(P) for P in eb]

    def nearest(seg, p):
        if len(seg) == 1:
            return seg[0]
        (x0, y0), (x1, y1) = seg
        dx, dy = x1 - x0, y1 - y0
        L2 = dx * dx + dy * dy
        t = 0.0 if L2 == 0 else max(0.0, min(1.0, ((p[0] - x0) * dx + (p[1] - y0) * dy) / L2))
        return (x0 + t * dx, y0 + t * dy)
    best = None
    for p in fa:
        q = nearest(fb, p)
        d = math.hypot(p[0] - q[0], p[1] - q[1])
        if best is None or d < best[0]:
            best = (d, p[0] - q[0], p[1] - q[1])
    for q in fb:
        p = nearest(fa, q)
        d = math.hypot(p[0] - q[0], p[1] - q[1])
        if best is None or d < best[0]:
            best = (d, p[0] - q[0], p[1] - q[1])
    ok = False
    if best[0] > 0:
        nx, ny = arb(best[1] / best[0]), arb(best[2] / best[0])
        need = 2 * CONST["R"] * (nx * nx + ny * ny).sqrt()
        ok = all(pos(((P[0] - S_[0]) * nx + (P[1] - S_[1]) * ny).rng() - need)
                 for P in ea for S_ in eb)
    G.gcache[key] = ok
    return ok


def apart_in_time(pa, pb, t_end, depth_max=40):
    """The balls of the two pieces are more than 2R apart at every instant
    at which both are on them. pa is a moving piece: its arc is bisected,
    the times at which its ball is on a sub-arc are enclosed, and the
    other ball is located during those times."""
    four_r2 = 4 * CONST["R"] ** 2
    D0 = sub(pa.A, pb.A)
    stack = [(ZERO, pa.smax, 0)]
    budget = 200000
    while stack:
        p, q, d = stack.pop()
        budget -= 1
        if budget < 0:
            raise Split("timing undecided (budget)")
        ta, tb = t_at(pa, p, False), t_at(pa, q, True)
        if t_end is not None and bool(ta > t_end):
            continue                               # every object ball is pocketed
        if pb.t1 is not None and bool(ta > pb.t1.upper()):
            continue
        if bool(tb < pb.t0.lower()):
            continue
        sig = p.union(q)
        if pb.kind == "rest":
            dx = D0[0] + pa.u[0] * sig
            dy = D0[1] + pa.u[1] * sig
        else:
            ar = arc_range(pb, ta, tb)
            if ar is None:
                continue
            tau = ar[0].union(ar[1])
            dx = D0[0] + pa.u[0] * sig - pb.u[0] * tau
            dy = D0[1] + pa.u[1] * sig - pb.u[1] * tau
        rx, ry = dx.rng(), dy.rng()
        if pos(rx * rx + ry * ry - four_r2):
            continue
        if d >= depth_max:
            raise Split("timing undecided (depth)")
        m = ((p + q) / 2).mid()
        stack += [(p, m, d + 1), (m, q, d + 1)]


def separate_after_collision(pa, pb):
    """The two balls that have just collided: both pieces start at the
    same instant at distance exactly 2R, so the squared distance minus
    4R^2 is x g(x) in the time x since the collision; g > 0 until the
    first of the two pieces ends."""
    a = CONST["A"]
    r0 = sub(pa.A, pb.A)
    w1 = (pa.u[0] * pa.v0 - pb.u[0] * pb.v0, pa.u[1] * pa.v0 - pb.u[1] * pb.v0)
    w2 = ((pa.u[0] - pb.u[0]) * (-a / 2), (pa.u[1] - pb.u[1]) * (-a / 2))
    g0 = (dot(r0, w1) * 2).rng()
    g1 = (dot(w1, w1) + dot(r0, w2) * 2).rng()
    g2 = (dot(w1, w2) * 2).rng()
    g3 = dot(w2, w2).rng()
    xmax = (pa.t1 - pa.t0).upper()
    xb = (pb.t1 - pb.t0).upper()
    if bool(xb < xmax):
        xmax = xb
    stack = [(ZERO, xmax, 0)]
    while stack:
        p, q, d = stack.pop()
        X = p.union(q)
        if pos(g0 + X * (g1 + X * (g2 + X * g3))):
            continue
        if d > 60:
            raise Split("the pair that has just collided may not separate")
        m = ((p + q) / 2).mid()
        stack += [(p, m, d + 1), (m, q, d + 1)]


def check_speeds(G, V, closed=False):
    """All timing conditions of the skeleton criterion for the ball V of
    speeds. Returns a small record; raises Split or Fail."""
    pieces, info = set_times(G, V, closed)
    t_end = info["t_end"]
    skip = {(id(x), id(y)) for x, y in G.designed}
    skip |= {(id(y), id(x)) for x, y in G.designed}
    same = {(id(x), id(y)) for x, y in G.same_start} | {(id(y), id(x)) for x, y in G.same_start}
    for x, y in G.same_start:
        separate_after_collision(x, y)
    n_geo = n_win = n_time = 0
    for i in range(len(pieces)):
        pa = pieces[i]
        for pb in pieces[i + 1:]:
            if pa.ball == pb.ball:
                continue
            k = (id(pa), id(pb))
            if k in skip or k in same:
                continue
            if pa.kind == "rest" and pb.kind == "rest" and pa.e0 == 0 and pb.e0 == 0:
                continue                           # admissibility of the configuration
            if pa.e1 is not None and pa.e1 == pb.e0:
                continue                           # one ends at the event where the other begins
            if pb.e1 is not None and pb.e1 == pa.e0:
                continue
            # only the cue ball is on the table after t_end
            if bool(pa.t0.lower() > t_end) or bool(pb.t0.lower() > t_end):
                continue
            if pa.t1 is not None and bool(pa.t1.upper() < pb.t0.lower()):
                n_win += 1
                continue
            if pb.t1 is not None and bool(pb.t1.upper() < pa.t0.lower()):
                n_win += 1
                continue
            ga = pa if pa.A is not None and pa.e0 != ("rest",) else None
            gb = pb if pb.e0 != ("rest",) else None
            if ga is not None and gb is not None and separated_geometry(G, pa, pb):
                n_geo += 1
                continue
            n_time += 1
            if pa.kind == "rest" and pb.kind == "rest":
                rx, ry = (pa.A[0] - pb.A[0]).rng(), (pa.A[1] - pb.A[1]).rng()
                if not pos(rx * rx + ry * ry - 4 * CONST["R"] ** 2):
                    raise Split("two resting balls not separated")
                continue
            if pa.kind == "move":
                apart_in_time(pa, pb, t_end)
            else:
                apart_in_time(pb, pa, t_end)
    info.update(n_geo=n_geo, n_win=n_win, n_time=n_time)
    return info


def check_admissible(data):
    C = CONST
    pts = [(arb(float(p[0])), arb(float(p[1]))) for p in [data["cue"]] + data["balls"]]
    for i, p in enumerate(pts):
        if not (pos(p[0] - C["R"]) and pos(C["L"] - C["R"] - p[0])
                and pos(p[1] - C["R"]) and pos(C["W"] - C["R"] - p[1])):
            raise Fail("a ball is not inside the cushion lines")
        for Pk in C["POCKETS"].values():
            if not pos((p[0] - Pk[0]) ** 2 + (p[1] - Pk[1]) ** 2 - C["RHO"] ** 2):
                raise Fail("a ball is inside a pocket disk")
        for q in pts[i + 1:]:
            if not pos((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 - 4 * C["R"] ** 2):
                raise Fail("two balls overlap")


# ------------------------------------------------------------------ drivers
def plan_of(data, prec):
    """The events at the stored stroke, from certify_arb.py: a proposal."""
    import certify_arb as CA
    keep = ctx.prec
    ctx.prec = 1200
    try:
        lines = []
        CA.run(arb(float(data["v0"])), arb(float(data["phi"])), data, CA.constants(), lines.append)
    finally:
        ctx.prec = keep
    ev_re = re.compile(r"\s*(\d+)\s+(bb|wall|pocket|stop)\s+(\S+)(?:\s+(\S+))?\s+t>=")
    plan = []
    for ln in lines:
        m = ev_re.match(ln)
        if m and m.group(2) != "stop":
            plan.append((m.group(2), m.group(3), m.group(4)))
    return plan


def domain(phistar, a, b):
    """A point phic and a bound h with [phic - h, phic + h] containing
    phi* + [a, b] (a, b and phi* exact rationals)."""
    lo_end, hi_end = phistar + a, phistar + b
    c = Q((lo_end + hi_end) / 2).mid()             # an exact dyadic point near the middle
    h1, h2 = (Q(hi_end) - c).upper(), (c - Q(lo_end)).upper()
    h = h1 if bool(h1 > h2) else h2
    if not pos(h):
        h = (h1.union(h2)).upper()
    return c, h


def read_pieces(path, dminus, dplus):
    """Pieces of offsets from a stored output, as exact rationals, checked
    to be contiguous and to cover [-dminus, dplus]."""
    out = []
    for a, b in re.findall(r"^\s+\[([^,\]]+), ([^\]]+)\]\s+timing pairs", open(path).read(), re.M):
        vals = []
        for s in (a, b):
            s = s.strip()
            if s == "0":
                vals.append(Fraction(0))
            else:
                m = re.fullmatch(r"(-?\d+)\*2\^(-?\d+)", s)
                vals.append(Fraction(int(m.group(1))) * Fraction(2) ** int(m.group(2)))
        out.append(tuple(vals))
    out.sort()
    if not out or out[0][0] > -Fraction(dminus) or out[-1][1] < Fraction(dplus):
        raise Fail(f"{path}: the pieces do not cover the window")
    if any(out[i][1] != out[i + 1][0] for i in range(len(out) - 1)) or any(a >= b for a, b in out):
        raise Fail(f"{path}: the pieces are not contiguous")
    return out


def vball(lo, hi):
    """Ball containing the interval [lo, hi] of exact rationals."""
    return Q((lo + hi) / 2) + UNIT * Q((hi - lo) / 2)


def verify_rectangle(data, plan, pieces, vlo, vhi, N, label, closed=False, vc_floor=None,
                     quiet=False):
    """Every stroke with direction in phi* + one of the pieces and speed in
    [vlo, vhi] realizes the plan and pockets every object ball, and its
    evolution is defined to the end. In closed mode: every such stroke
    whose speed exceeds the critical speed of its direction."""
    phistar = Fraction(float(data["phi"]))
    t0 = time.time()
    stats = {"sub": 0, "minpot": None, "walls": set(), "geo": 0, "time": 0, "free": ZERO}
    for a, b in pieces:
        phic, h = domain(phistar, a, b)
        G = Geometry(data, plan, phic, h, N)
        lo_v = vlo
        if closed:
            # start just below the least critical speed of this piece of directions
            vc2 = vc_range(G)[0]
            lo_v = Fraction(float(vc2.sqrt().lower())) - Fraction(1, 10 ** 9)
            if lo_v >= vhi:
                raise Fail("closed mode: the speed range lies below the critical speed")
        stack = [(lo_v, vhi, 0)]
        while stack:
            x, y, d = stack.pop()
            try:
                info = check_speeds(G, vball(x, y), closed)
            except Split as exc:
                if d >= 24:
                    raise Fail(f"{label}: speeds [{float(x)}, {float(y)}]: {exc}")
                m = (x + y) / 2
                stack += [(m, y, d + 1), (x, m, d + 1)]
                continue
            stats["sub"] += 1
            stats["walls"].add(info["tail_walls"])
            if bool(info["free"] > stats["free"]):
                stats["free"] = info["free"]
            stats["geo"] += info["n_geo"]
            stats["time"] += info["n_time"]
            mp_ = info["minpot"]
            if stats["minpot"] is None or bool(mp_ < stats["minpot"]):
                stats["minpot"] = mp_
    if not quiet:
        w = sorted(stats["walls"])
        entry = float(stats["minpot"].sqrt().lower()) if pos(stats["minpot"]) else 0.0
        print(f"  {label}: VERIFIED, {len(pieces)} piece(s) of directions, "
              f"{stats['sub']} range(s) of speeds found by bisection; "
              f"slowest pocket entry >= {entry:.6g} m/s; cue ball followed to rest "
              f"through {w[0] if len(w) == 1 else str(w[0]) + ' to ' + str(w[-1])} "
              f"cushion contact(s) after its last collision, over a path of at most "
              f"{math.ceil(float(stats['free'].upper()) * 1e4) / 1e4:.4f} m, to a point clear "
              f"of every cushion line and pocket disk; "
              f"pairs settled by geometry {stats['geo']}, by timing {stats['time']}; "
              f"{time.time() - t0:.0f} s", flush=True)
    return stats


def vc_range(G):
    """(lower, upper) bounds of V_c^2 = max over the designated moving
    pieces of (beta + 2 a l)/alpha over the piece of directions, the
    piece that attains the upper bound, and the largest upper bound among
    the others."""
    cands = []
    for nm in G.names:
        for pc in G.pieces[nm]:
            if pc.kind == "move" and pc.be1 is not None and isinstance(pc.e1, int):
                r = (pc.be1 / pc.al).rng()
                cands.append((r.lower(), r.upper(), (pc.ball, pc.e0, pc.e1)))
    top = max(cands, key=lambda c: float(c[1]))
    lo_ = max((c[0] for c in cands), key=float)
    others = max((c[1] for c in cands if c[2] != top[2]), key=float)
    return lo_, top[1], top[2], top[0], others


def run_miss(data, plan, offset, hw, N, label):
    phistar = Fraction(float(data["phi"]))
    a, b = Fraction(offset) - Fraction(hw), Fraction(offset) + Fraction(hw)
    phic, h = domain(phistar, a, b)
    try:
        Geometry(data, plan, phic, h, N, miss_ok=True)
    except Miss as exc:
        print(f"  {label}: VERIFIED MISS on phi* + {offset} +/- {hw}: {exc}; no stroke "
              f"with direction in this box realizes the event list, at any speed", flush=True)
        return True
    raise Fail(f"{label}: the skeleton is realized geometrically on this box")


def miss_interval(data, plan, a, b, N, depth=0, max_depth=16):
    """Number of intervals on which a miss is verified, their union being
    phi* + [a, b] (a < b exact rationals). An undecided interval is cut at
    its exact midpoint; the two halves share that point."""
    if not a < b:
        raise Fail("interval endpoints out of order")
    phistar = Fraction(float(data["phi"]))
    try:
        Geometry(data, plan, *domain(phistar, a, b), N, miss_ok=True)
    except Miss:
        return 1
    except Fail as exc:
        if depth >= max_depth:
            raise Fail(f"undecided on phi* + [{float(a):.6e}, {float(b):.6e}]: {exc}")
        m = (a + b) / 2
        return (miss_interval(data, plan, a, m, N, depth + 1, max_depth)
                + miss_interval(data, plan, m, b, N, depth + 1, max_depth))
    raise Fail(f"the skeleton is realized geometrically on phi* + [{float(a):.6e}, {float(b):.6e}]")


def run_miss_interval(data, plan, a, b, N, label):
    n = miss_interval(data, plan, Fraction(a), Fraction(b), N)
    print(f"  {label}: VERIFIED MISS on phi* + [{a}, {b}] ({n} intervals); no stroke "
          f"with direction in this interval realizes the event list, at any speed", flush=True)
    return True


CHAIN, CLUSTER = "proof/witness_21.json", "construction/cluster_21.json"
MISS_UP, MISS_DOWN = ("9.0455e-43", "1.6e-42"), ("-4e-43", "-4.3587e-44")
DM, DP = "4.3586e-44", "9.0454e-43"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", nargs="?", default="all",
                    choices=["all", "ribbon", "window", "miss", "vc", "edge", "closed", "cluster"])
    ap.add_argument("--prec", type=int, default=600)
    ap.add_argument("--degree-chain", type=int, default=4)
    ap.add_argument("--degree-cluster", type=int, default=6)
    args = ap.parse_args()
    ctx.prec = args.prec
    set_constants()
    todo = (["ribbon", "window", "miss", "vc", "edge", "closed", "cluster"]
            if args.what == "all" else [args.what])
    print(f"verify_arb.py  Model M, Arb ball arithmetic, {args.prec} bits; Taylor models of "
          f"degree {args.degree_chain} (chain) and {args.degree_cluster} (cluster)")
    t0 = time.time()
    try:
        chain = json.load(open(os.path.join(ROOT, CHAIN)))
        check_admissible(chain)
        plan = plan_of(chain, args.prec)
        n = (len(plan), sum(e[0] == "bb" for e in plan), sum(e[0] == "wall" for e in plan),
             sum(e[0] == "pocket" for e in plan))
        print(f"chain witness ({CHAIN}): plan of {n[0]} events (bb {n[1]}, wall {n[2]}, pocket {n[3]})")
        v0 = Fraction(float(chain["v0"]))
        box = [(-Fraction("1e-90"), Fraction("1e-90"))]
        win = os.path.join(ROOT, "proof/certificates/window/sub_-0.05_0.txt")
        N = args.degree_chain
        if "ribbon" in todo:
            verify_rectangle(chain, plan, box, v0 - Fraction("2.3"), Fraction(12), N,
                             "Theorem B, V0 in [V0* - 2.3, 12], |phi - phi*| <= 1e-90")
        if "window" in todo:
            pcs = read_pieces(win, DM, DP)
            verify_rectangle(chain, plan, pcs, Fraction("9.321315"), Fraction(12), N,
                             f"Theorems C(i) and D(ii), V0 in [9.321315, 12], phi in "
                             f"phi* + [-{DM}, {DP}]")
        if "miss" in todo:
            run_miss(chain, plan, "9.0455e-43", "1e-90", N, "Theorem C(ii), upper side")
            run_miss(chain, plan, "-4.3587e-44", "1e-90", N, "Theorem C(ii), lower side")
            run_miss_interval(chain, plan, *MISS_UP, N, "Theorem C(ii), upper side")
            run_miss_interval(chain, plan, *MISS_DOWN, N, "Theorem C(ii), lower side")
        if "vc" in todo:
            pcs = read_pieces(win, DM, DP)
            phistar = Fraction(float(chain["phi"]))
            lo_, hi_, whos, dom = None, None, set(), True
            for a, b in pcs:
                r = vc_range(Geometry(chain, plan, *domain(phistar, a, b), N))
                lo_ = r[0] if lo_ is None or bool(r[0] < lo_) else lo_
                hi_ = r[1] if hi_ is None or bool(r[1] > hi_) else hi_
                whos.add(r[2])
                dom = dom and bool(r[4] < r[3])
            r = vc_range(Geometry(chain, plan, *domain(phistar, *box[0]), N))
            if not (dom and len(whos) == 1 and bool(r[4] < r[3])):
                raise Fail("Theorem D(i): the critical piece is not decided")
            print(f"  Theorem D(i): VERIFIED, the critical piece is {whos.pop()} on every "
                  f"piece of the window; V_c in [{float(lo_.sqrt().lower()):.7f}, "
                  f"{float(hi_.sqrt().upper()):.7f}] m/s over the window; at phi* +/- 1e-90, "
                  f"V_c in [{r[0].sqrt().lower().str(17, radius=False)}, "
                  f"{r[1].sqrt().upper().str(17, radius=False)}] m/s", flush=True)
        if "edge" in todo:
            verify_rectangle(chain, plan, box, Fraction("9.3212701695"), Fraction("9.321315"), N,
                             "Theorem D(iii), V0 in [9.3212701695, 9.321315], |phi - phi*| <= 1e-90")
        if "closed" in todo:
            pcs = read_pieces(win, DM, DP)
            verify_rectangle(chain, plan, pcs, None, Fraction("9.321315"), N,
                             f"Theorem D(iv), V_c(phi) < V0 <= 9.321315, phi in "
                             f"phi* + [-{DM}, {DP}]", closed=True)
        if "cluster" in todo:
            cl = json.load(open(os.path.join(ROOT, CLUSTER)))
            check_admissible(cl)
            cplan = plan_of(cl, args.prec)
            n = (len(cplan), sum(e[0] == "bb" for e in cplan), sum(e[0] == "wall" for e in cplan),
                 sum(e[0] == "pocket" for e in cplan))
            print(f"cluster ({CLUSTER}): plan of {n[0]} events (bb {n[1]}, wall {n[2]}, pocket {n[3]})")
            pcs = read_pieces(os.path.join(ROOT, "proof/certificates/cluster/window.txt"),
                              "2.5e-5", "9.15e-4")
            vc = Fraction(float(cl["v0"]))
            verify_rectangle(cl, cplan, pcs, vc - Fraction("0.01"), vc, args.degree_cluster,
                             "Theorem E, V0 in [V0 - 0.01, V0], phi in phi + [-2.5e-5, 9.15e-4]")
    except (Fail, Miss) as exc:
        print(f"\nNOT VERIFIED: {exc}")
        return 1
    print(f"\nwall time {time.time() - t0:.0f} s")
    print("ALL VERIFIED: every statement above holds for every stroke of its set.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
