"""
certify_window.py -- certify the whole window of directions at once.

Claim: every stroke with direction phi in [phi* - DMINUS, phi* + DPLUS]
and speed V0 in [V0* - DV, V0* + DV] realises the witness's event list
(the same 61 events, each ball's events in the same order) and pockets
all 21 object balls.

Why a plain box of directions cannot do this. Through twenty thin cuts
the true dynamics amplifies a change of direction by about 3e40 m/rad,
but a box of directions evaluated in interval arithmetic loses about
1e40 more (the dependency problem), which is why certify_mpmath.py and
certify_strip.py stop at boxes of width about 1e-85. The window is
about 1e-42 wide: 1e47 boxes.

The remedy is a first-order centered form in the one variable phi.
Every quantity q along the geometric construction of the skeleton is
represented over a piece [phic - h, phic + h] as

    q(phi) in c + D * (phi - phic),        |phi - phic| <= h,

with c a thin interval (the value at the centre, with rounding) and D
an interval enclosing the slope. Sums, differences and products
propagate exactly to first order; square roots and divisions use the
mean value theorem on the range; cos and sin of phi itself use their
derivatives over the piece. The box width enters only through the
second-order terms, so the enclosures stay as sharp as the dynamics
itself across pieces far wider than 1e-85.

The skeleton (geometry) is built in this arithmetic, exactly as in
certify_strip.py, including the checks that each designated event is
the first along its ray. The timing checks (pieces of different balls
never within 2R at the same instant; the pair that has just collided
separates) reuse certify_strip.py on the ranges of the centred forms.

An adaptive bisection covers the window: a piece that cannot be decided
is split, down to a minimum width. The output lists every certified
piece by its offsets from phi*. The pieces of offsets are contiguous.
The domain of directions on which a piece is certified is computed in
interval arithmetic and rounded outward (piece_domain), so it contains
phi* plus the piece, and the certified domains cover the window.

Run:  CERT_PREC=400 python certify_window.py [DMINUS DPLUS [DV]]
      CERT_PREC=400 python certify_window.py DMINUS DPLUS VA VB
      (V0 in V0* +/- DV, or V0 in V0* + [VA, VB]; defaults
      4.358e-44 9.045e-43 0.01)

Verify mode. With CERT_PIECES=<a stored output of this program> the
pieces of directions are not searched for by bisection: they are read
from that file (the exact offsets listed at its end), checked to be
contiguous and to cover [-DMINUS, DPLUS], and each is certified once.
A reader can thus check a stored certificate at the cost of its
certified pieces alone; the bisection that found them, most of whose
time goes into pieces that fail, is not repeated. The stored file is
used for the list of pieces only, never for a result.

Closed mode. With CERT_CLOSED=1 (and CERT_V_ABS=1, speeds VA VB in m/s)
the claim is about the strokes of the rectangle whose speed exceeds the
critical speed V_c(phi) of their direction: each of them realises the
event list. VA must lie below V_c on the whole window (certify_lower.py
encloses V_c). For a stroke above V_c every squared speed at the end of
a piece is positive, by the lemma on speed scaling; the enclosures of
these squared speeds over the rectangle are therefore cut at zero, and
all timing checks are made with the cut enclosures. Nothing is claimed
for the strokes of the rectangle at or below V_c, which do not realise
the list. The pocket-entry speeds have no positive lower bound here.
"""
import json
import os
import sys
import time

from mpmath import iv, mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import certify_strip as S  # noqa: E402

iv.prec = S.PREC
mp.prec = S.PREC
R, RHO, A, E, EC, Z = S.R, S.RHO, S.A, S.E, S.EC, S.Z
Fail, pos, lo, hi = S.Fail, S.pos, S.lo, S.hi


# ------------------------------------------------------- centred forms
class CF:
    """q(phi) in c + D*(phi - phic) on the current piece, T = [-h, h]."""
    __slots__ = ("c", "D")
    T = iv.mpf(0)

    def __init__(self, c, D=None):
        self.c = c if isinstance(c, type(Z)) else iv.mpf(c)
        self.D = Z if D is None else D

    @staticmethod
    def lift(x):
        return x if isinstance(x, CF) else CF(x)

    def range(self):
        return self.c + self.D * CF.T

    def __neg__(self):
        return CF(-self.c, -self.D)

    def __add__(self, o):
        o = CF.lift(o)
        return CF(self.c + o.c, self.D + o.D)

    __radd__ = __add__

    def __sub__(self, o):
        o = CF.lift(o)
        return CF(self.c - o.c, self.D - o.D)

    def __rsub__(self, o):
        return CF.lift(o) - self

    def __mul__(self, o):
        o = CF.lift(o)
        # (c1 + D1 t)(c2 + D2 t) = c1 c2 + (c1 D2 + c2 D1 + D1 D2 t) t
        return CF(self.c * o.c, self.c * o.D + o.c * self.D + self.D * o.D * CF.T)

    __rmul__ = __mul__

    def inv(self):
        rng = self.range()
        if not (pos(rng) or pos(-rng)):
            raise Fail("division by a form whose range contains zero")
        # 1/(c + D t) = 1/c - D t / (c (c + D t))
        return CF(1 / self.c, -self.D / (self.c * rng))

    def __truediv__(self, o):
        return self * CF.lift(o).inv()

    def __rtruediv__(self, o):
        return CF.lift(o) * self.inv()

    def sqrt(self):
        rng = self.range()
        if not pos(rng):
            raise Fail("square root of a form whose range is not positive")
        # sqrt(c + D t) = sqrt(c) + D t / (sqrt(c + D t) + sqrt(c))
        sc = iv.sqrt(self.c)
        return CF(sc, self.D / (iv.sqrt(rng) + sc))

    @classmethod
    def set_piece(cls, h):
        cls.T = iv.mpf([-h, h])

    @classmethod
    def cos_sin(cls, phic):
        """Forms of cos(phic + t) and sin(phic + t) over the piece."""
        phic_iv = iv.mpf(phic)
        PHI = phic_iv + cls.T
        return CF(iv.cos(phic_iv), -iv.sin(PHI)), CF(iv.sin(phic_iv), iv.cos(PHI))


# With CERT_TM_DEGREE=N (N >= 2) the geometry is carried in Taylor models
# of degree N instead of first-order centred forms (taylor_models.py);
# the two classes share the interface used below. Needed when the slopes
# computed in intervals inflate along a chain of near-frozen collisions.
TM_DEGREE = int(os.environ.get("CERT_TM_DEGREE", "0"))
if TM_DEGREE:
    import taylor_models as _TM  # noqa: E402
    _TM.Fail = Fail
    _TM.TM.N = TM_DEGREE
    CF = _TM.TM  # noqa: F811


def posr(x):
    return pos(x.range())


def negr(x):
    return pos(-x.range())


def rng(x):
    return x.range() if isinstance(x, CF) else x


# ----------------------------------------------------------- geometry
class Piece:
    """As in certify_strip.Piece, with geometry in centred forms. In
    addition al, be, be1 (centred forms in phi) record the speed scaling
    along the skeleton: on this piece the squared speed at arc length s is
    al * V0^2 - (be + 2 a s), so be1 = be + 2 a ell is the value at the end
    of the piece (Lemma on speed scaling)."""
    __slots__ = ("ball", "kind", "P", "u", "ell", "t0", "t1", "v0", "v1",
                 "e0", "e1", "al", "be", "be1")

    def __init__(self, ball, kind, P, t0, e0):
        self.ball, self.kind, self.P, self.t0, self.e0 = ball, kind, P, t0, e0
        self.u = self.ell = self.t1 = self.v0 = self.v1 = self.e1 = None
        self.al = self.be = self.be1 = None


def first_contact(P, u, Q, rad):
    """Smallest s > 0 with |P + s u - Q| = rad as a centred form, proved a
    simple first root; None if provably no root ahead."""
    d = (P[0] - Q[0], P[1] - Q[1])
    b = d[0] * u[0] + d[1] * u[1]
    c = d[0] * d[0] + d[1] * d[1] - rad * rad
    if not posr(c):
        raise Fail("start inside a contact disk")
    if posr(b):
        return None
    disc = b * b - c
    if negr(disc):
        return None
    if not posr(disc):
        raise Fail("tangential contact cannot be excluded")
    if not posr(-b):
        raise Fail("approach direction undecided")
    return -b - disc.sqrt()


def wall_distance(P, u, wall):
    name, axis, val = wall
    p, du = P[axis], u[axis]
    if name in ("left", "bottom"):
        if posr(-du):
            return (p - val) / (-du)
    else:
        if posr(du):
            return (CF(val) - p) / du
    if posr(du) or negr(du):
        return None
    raise Fail("direction parallel to a wall undecided")


def end_piece(pc, s, event):
    """s: centred form (or interval) arc length of the piece."""
    sr = rng(s)
    pc.ell = s
    if pc.al is not None:
        pc.be1 = pc.be + s * (2 * A)
    pc.v1 = S.travel(pc.v0, sr)
    pc.t1 = pc.t0 + 2 * sr / (pc.v0 + pc.v1)
    pc.e1 = event
    return (pc.P[0] + s * pc.u[0], pc.P[1] + s * pc.u[1])


def check_single(pc, s, ignore_wall=None, ignore_pocket=None):
    """No cushion or pocket is met on the piece before arc length s."""
    sr = rng(s)
    for wall in S.WALLS:
        if wall[0] == ignore_wall:
            continue
        d = wall_distance(pc.P, pc.u, wall)
        if d is not None and not pos(d.range() - sr):
            raise Fail(f"{pc.ball}: cushion {wall[0]} may come first")
    for k, Q in enumerate(S.POCKETS):
        if k == ignore_pocket:
            continue
        try:
            d = first_contact(pc.P, pc.u, Q, RHO)
        except Fail as exc:
            if "tangential" in str(exc) and passes_beyond(pc.P, pc.u, Q, RHO, sr):
                continue                    # the near-tangent lies beyond the end of the piece
            raise Fail(f"{pc.ball}: pocket {S.POCKET_NAMES[k]}: {exc}")
        if d is not None and not pos(d.range() - sr):
            raise Fail(f"{pc.ball}: pocket {S.POCKET_NAMES[k]} may come first")


def passes_beyond(P, u, Q, rad, sr):
    """True if any entry of the ray into the disk of radius rad about Q
    provably happens beyond the arc length range sr (centred-form inputs)."""
    d = (P[0] - Q[0], P[1] - Q[1])
    b = (d[0] * u[0] + d[1] * u[1]).range()
    disc = b * b - (d[0] * d[0] + d[1] * d[1]).range() + rad * rad
    root = iv.sqrt(iv.mpf([0, max(S.hi(disc), 0)]))
    return pos(-b - root - sr)


def reflect(pc, wall, s, event):
    C = list(end_piece(pc, s, event))
    C[wall[1]] = CF(wall[2])                     # exactly on the line
    ux, uy = pc.u
    if wall[1] == 0:
        ux = ux * (-EC)
    else:
        uy = uy * (-EC)
    f2 = ux * ux + uy * uy
    f = f2.sqrt()
    np_ = Piece(pc.ball, "move", tuple(C), pc.t1, event)
    np_.u, np_.v0 = (ux / f, uy / f), f.range() * pc.v1
    np_.al, np_.be = f2 * pc.al, f2 * pc.be1
    return np_


def cue_pocketed(pc, stop_s):
    """As certify_strip.cue_pocketed, with geometry in centred forms."""
    best = None
    for k, Q in enumerate(S.POCKETS):
        try:
            d = first_contact(pc.P, pc.u, Q, RHO)
        except Fail:
            continue
        if d is not None and (best is None or hi(d.range()) < hi(best[1].range())):
            best = (k, d)
    if best is None or not pos(stop_s - best[1].range()):
        return None
    try:
        check_single(pc, best[1], ignore_pocket=best[0])
    except Fail:
        return None
    return best


def build(w, V, phic, h, plan_t):
    """Build the skeleton over the piece phic +/- h (phic an mpf) with
    speeds V (interval). plan_t carries the designated cushions and
    pockets. Returns what certify_strip.build returns, with geometry as
    centred forms."""
    S.check_precision()
    CF.set_piece(h)
    n = len(w["balls"])
    names = ["cue"] + [f"b{i}" for i in range(n)]
    pieces = {nm: [] for nm in names}
    cur = {}
    for nm, p in zip(names, [w["cue"]] + w["balls"]):
        pc = Piece(nm, "rest", (CF(p[0]), CF(p[1])), Z, 0)
        pieces[nm].append(pc)
        cur[nm] = pc
    cue = cur["cue"]
    cue.kind = "move"
    cue.u = CF.cos_sin(phic)
    cue.v0 = V
    cue.al, cue.be = CF(1), CF(0)
    walls = {wl[0]: wl for wl in S.WALLS}
    same_start, designed, potted = [], [], []
    for ev_i, ev in enumerate(plan_t, start=1):
        if ev[0] == "bb":
            a_, b_ = ev[1], ev[2]
            mover, rest = (a_, b_) if cur[a_].kind == "move" else (b_, a_)
            pm, pr = cur[mover], cur[rest]
            if pm.kind != "move" or pr.kind != "rest":
                raise Fail(f"event {ev_i}: not a moving-onto-resting collision")
            s = first_contact(pm.P, pm.u, pr.P, 2 * R)
            if s is None:
                raise Fail(f"event {ev_i}: planned contact does not occur")
            check_single(pm, s)
            C = end_piece(pm, s, ev_i)
            pr.t1, pr.e1 = pm.t1, ev_i
            designed.append((pm, pr))
            nx, ny = (pr.P[0] - C[0]) / (2 * R), (pr.P[1] - C[1]) / (2 * R)
            un = pm.u[0] * nx + pm.u[1] * ny
            if not posr(un):
                raise Fail(f"event {ev_i}: not approaching")
            k = un * ((1 + E) / 2)
            wx, wy = pm.u[0] - k * nx, pm.u[1] - k * ny
            f2 = wx * wx + wy * wy
            f = f2.sqrt()
            k2 = k * k
            nm_ = Piece(mover, "move", C, pm.t1, ev_i)
            nm_.u, nm_.v0 = (wx / f, wy / f), f.range() * pm.v1
            nm_.al, nm_.be = f2 * pm.al, f2 * pm.be1
            nr = Piece(rest, "move", pr.P, pm.t1, ev_i)
            nr.u, nr.v0 = (nx, ny), k.range() * pm.v1
            nr.al, nr.be = k2 * pm.al, k2 * pm.be1
            pieces[mover].append(nm_)
            pieces[rest].append(nr)
            cur[mover], cur[rest] = nm_, nr
            same_start.append((nm_, nr))
        elif ev[0] == "wall":
            pc = cur[ev[1]]
            wall = walls[ev[2]]
            s = wall_distance(pc.P, pc.u, wall)
            if s is None:
                raise Fail(f"event {ev_i}: designated cushion not ahead")
            check_single(pc, s, ignore_wall=wall[0])
            np_ = reflect(pc, wall, s, ev_i)
            pieces[pc.ball].append(np_)
            cur[pc.ball] = np_
        else:                                                # pocket
            pc = cur[ev[1]]
            k = ev[2]
            s = first_contact(pc.P, pc.u, S.POCKETS[k], RHO)
            if s is None:
                raise Fail(f"event {ev_i}: designated pocket not ahead")
            check_single(pc, s, ignore_pocket=k)
            end_piece(pc, s, ev_i)
            cur[pc.ball] = None
            if pc.ball == "cue":
                raise Fail("cue ball pocketed")
            potted.append((pc.ball, S.POCKET_NAMES[k], pc.t1, pc.v1))
    if len(potted) != n:
        raise Fail("plan does not pocket every object ball")
    t_end = max(hi(p[2]) for p in potted)
    # Follow the cue ball to the end of its motion, as in
    # certify_strip.build: through its cushion contacts until it comes to
    # rest or is pocketed, every step decided for all strokes at once.
    pc = cur["cue"]
    wall_times, stop_time = [], None
    n_walls, tail_end = 0, None
    live = True
    for _ in range(S.MAX_TAIL):
        stop_s = pc.v0 * pc.v0 / (2 * A)
        best = None
        for wall in S.WALLS:
            d = wall_distance(pc.P, pc.u, wall)
            if d is not None and (best is None or hi(d.range()) < hi(best[1].range())):
                best = (wall, d)
        if best is None:
            raise Fail("cue: no cushion ahead")
        wall, s = best
        if pos(s.range() - stop_s):               # no cushion before the stop
            try:
                check_single(pc, stop_s)
            except Fail:
                pk = cue_pocketed(pc, stop_s)
                if pk is None:
                    raise
                end_piece(pc, pk[1], "x")
                tail_end = "pocketed"
                break
            pc.ell, pc.v1, pc.e1 = stop_s, Z, "x"
            pc.t1 = pc.t0 + pc.v0 / A
            stop_time = pc.t1
            if live and lo(pc.t1) <= t_end:
                P = (pc.P[0] + pc.u[0] * stop_s, pc.P[1] + pc.u[1] * stop_s)
                pieces["cue"].append(Piece("cue", "rest", P, pc.t1, "x"))
            tail_end = "rest"
            break
        if not pos(stop_s - s.range()):
            raise Fail("cue may stop exactly at a cushion")
        try:
            check_single(pc, s, ignore_wall=wall[0])
        except Fail:
            pk = cue_pocketed(pc, stop_s)
            if pk is None:
                raise
            end_piece(pc, pk[1], "x")
            tail_end = "pocketed"
            break
        np_ = reflect(pc, wall, s, "x")
        n_walls += 1
        if lo(pc.t1) <= t_end:
            wall_times.append(pc.t1)
        live = live and lo(pc.t1) <= t_end
        if live:
            pieces["cue"].append(np_)
        pc = np_
    if tail_end is None:
        raise Fail("cue: too many cushion contacts after its last planned event")
    S.note_tail(potted, wall_times, stop_time, n_walls, tail_end)
    return pieces, same_start, designed, potted, t_end


def to_intervals(pieces, same_start, designed):
    """Range-valued copies of the pieces for certify_strip.check_pairs."""
    conv = {}
    for nm, ps in pieces.items():
        out = []
        for pc in ps:
            q = S.Piece(pc.ball, pc.kind, (rng(pc.P[0]), rng(pc.P[1])), pc.t0, pc.e0)
            q.u = None if pc.u is None else (rng(pc.u[0]), rng(pc.u[1]))
            q.ell = None if pc.ell is None else rng(pc.ell)
            q.t1, q.v0, q.v1, q.e1 = pc.t1, pc.v0, pc.v1, pc.e1
            conv[id(pc)] = q
            out.append(q)
        pieces[nm] = out
    ss = [(conv[id(a)], conv[id(b)]) for a, b in same_start]
    ds = [(conv[id(a)], conv[id(b)]) for a, b in designed]
    return pieces, ss, ds


def certify_piece(w, V, phic, h, plan_t):
    pieces, same_start, designed, potted, t_end = build(w, V, phic, h, plan_t)
    pieces, same_start, designed = to_intervals(pieces, same_start, designed)
    n_pairs, n_time = S.check_pairs(pieces, same_start, designed, t_end)
    return potted, n_pairs, n_time


# ------------------------------------------------------------ driver
def exact(x):
    """An mpf is printed as it is; mp.mpf(x) would round it."""
    if not isinstance(x, mp.mpf):
        x = mp.mpf(x)
    return f"{'-' if x < 0 else ''}{x.man}*2^{x.exp}" if x.man else "0"


def piece_domain(PHISTAR, a, b):
    """Centre phic and half-width h (both mpf) of a domain of directions
    [phic - h, phic + h] that contains phi* + [a, b]. PHISTAR is the
    interval enclosing phi*; a and b are mpf offsets. The two ends are
    enclosed in interval arithmetic, the centre is a point between them,
    and h is an upper bound of its distance to either end. (Forming
    phi* + (a + b)/2 in point arithmetic would round the centre and
    shift the domain off the piece.)"""
    lo_end = PHISTAR + iv.mpf(a)
    hi_end = PHISTAR + iv.mpf(b)
    phic = lo((lo_end + hi_end) / 2)
    c = iv.mpf(phic)
    h = max(hi(c - lo_end), hi(hi_end - c))
    if not h > 0:
        raise Fail("empty piece of directions")
    return phic, h


VERBOSE = os.environ.get("CERT_VERBOSE") == "1"
PIECES_FILE = os.environ.get("CERT_PIECES")


def read_pieces(path, dminus, dplus):
    """The pieces of offsets listed in a stored output, as exact mpf
    pairs, checked to be contiguous and to cover [-dminus, dplus]."""
    import re

    def val(txt):
        txt = txt.strip()
        if txt == "0":
            return mp.mpf(0)
        m = re.fullmatch(r"(-?\d+)\*2\^(-?\d+)", txt)
        if m is None:
            raise Fail(f"cannot read the offset {txt!r}")
        man = int(m.group(1))
        if man.bit_length() > S.PREC:
            raise Fail("a stored offset has more bits than the working precision")
        return mp.ldexp(mp.mpf(man), int(m.group(2)))      # exact
    out = [(val(a), val(b)) for a, b in
           re.findall(r"^\s+\[([^,\]]+), ([^\]]+)\]\s+timing pairs", open(path).read(), re.M)]
    out.sort()
    if not out:
        raise Fail("no pieces found in the stored output")
    if not (out[0][0] <= -dminus and out[-1][1] >= dplus):
        raise Fail("the stored pieces do not cover the window")
    if not all(out[i][1] == out[i + 1][0] for i in range(len(out) - 1)):
        raise Fail("the stored pieces are not contiguous")
    if not all(a < b for a, b in out):
        raise Fail("an empty stored piece")
    return out


def main():
    path = os.environ.get("CERT_WITNESS", os.path.join(S.HERE, "witness_21.json"))
    w = json.load(open(path))
    args = sys.argv[1:]
    # Decimal arguments are enclosed in intervals and rounded outward, so
    # the certified window and speed range contain the decimal ones.
    dminus = hi(iv.mpf(args[0] if len(args) > 0 else "4.358e-44"))
    dplus = hi(iv.mpf(args[1] if len(args) > 1 else "9.045e-43"))
    if len(args) > 3 and S.V_ABS:            # V0 in [VA, VB] m/s
        V = iv.mpf([lo(iv.mpf(args[2])), hi(iv.mpf(args[3]))])
        vlabel = f"V0 in [{args[2]}, {args[3]}] m/s"
    elif len(args) > 3:                      # V0 in V0* + [VA, VB]
        V = iv.mpf(w["v0"]) + iv.mpf([lo(iv.mpf(args[2])), hi(iv.mpf(args[3]))])
        vlabel = f"V0 in V0* + [{args[2]}, {args[3]}]"
    else:                                    # V0 in V0* +/- DV
        dV = hi(iv.mpf(args[2] if len(args) > 2 else "0.01"))
        V = iv.mpf(w["v0"]) + iv.mpf([-dV, dV])
        vlabel = f"V0 in V0* +/- {mp.nstr(dV, 6)}"
    if S.CLOSED:
        if not (len(args) > 3 and S.V_ABS):
            print("closed mode needs CERT_V_ABS=1 and the speeds VA VB")
            return 1
        vlabel = f"V_c(phi) < V0 <= {args[3]} m/s (closed mode from {args[2]} m/s)"
    min_width = mp.mpf(os.environ.get("CERT_MIN_WIDTH", "1e-91"))   # give up below this piece width
    S.check_admissible(w)
    import certify_miss as M
    plan = S.plan_events(w)                  # proposal only
    plan_t = M.targets(w, plan)              # designated cushions and pockets
    PHISTAR = iv.mpf(w["phi"])
    print(f"window: phi* + [-{mp.nstr(dminus, 10)}, {mp.nstr(dplus, 10)}], "
          f"{vlabel}, {S.PREC} bits")
    print(f"  exact offsets: -{exact(dminus)}, +{exact(dplus)}")
    rel = os.path.relpath(os.path.abspath(path), os.path.dirname(S.HERE)).replace(os.sep, "/")
    print(f"  witness: {rel}" + (f", Taylor models of degree {TM_DEGREE}" if TM_DEGREE else ", first-order centred forms"))
    t0 = time.time()
    if PIECES_FILE:
        try:
            given = read_pieces(PIECES_FILE, dminus, dplus)
        except Fail as exc:
            print(f"\nNOT CERTIFIED: {exc}")
            return 1
        print(f"  verify mode: {len(given)} pieces of directions read from a "
              f"stored output; no bisection")
        stack = given[::-1]
        min_width = mp.inf          # a piece that fails is not split
    else:
        stack = [(-dminus, dplus)]
    done = []
    tails = []
    n_try = 0
    min_pot = None
    while stack:
        a, b = stack.pop()
        phic, h = piece_domain(PHISTAR, a, b)
        n_try += 1
        t1 = time.time()
        try:
            potted, n_pairs, n_time = certify_piece(w, V, phic, h, plan_t)
        except Fail as exc:
            if VERBOSE:
                print(f"  piece [{mp.nstr(a, 8)}, {mp.nstr(b, 8)}] width {mp.nstr(b - a, 4)}: "
                      f"FAIL after {time.time() - t1:.1f} s: {exc}", flush=True)
            if b - a < min_width:
                print(f"\nNOT CERTIFIED: piece [{mp.nstr(a, 12)}, {mp.nstr(b, 12)}] "
                      f"below minimum width: {exc}")
                return 1
            m = (a + b) / 2
            stack += [(m, b), (a, m)]
            continue
        v = min(lo(p[3]) for p in potted)
        min_pot = v if min_pot is None else min(min_pot, v)
        done.append((a, b, n_time))
        tails.append(dict(S.TAIL))
        if VERBOSE:
            print(f"  piece [{mp.nstr(a, 8)}, {mp.nstr(b, 8)}] width {mp.nstr(b - a, 4)}: "
                  f"ok in {time.time() - t1:.1f} s ({n_time} timing pairs)", flush=True)
        if len(done) % 20 == 0:
            print(f"  {len(done)} pieces certified, {len(stack)} pending, "
                  f"{time.time() - t0:.0f} s", flush=True)
    done.sort()
    # the pieces of offsets are contiguous and cover [-dminus, dplus];
    # each was certified on a domain that contains it (piece_domain)
    assert done[0][0] <= -dminus and done[-1][1] >= dplus
    assert all(done[i][1] == done[i + 1][0] for i in range(len(done) - 1))
    S.check_precision()
    widths = [b - a for a, b, _ in done]
    print(f"\npieces certified            : {len(done)} (of {n_try} tried)")
    print(f"piece widths                : {mp.nstr(min(widths), 4)} to "
          f"{mp.nstr(max(widths), 4)}")
    if S.CLOSED:
        print("min pocket entry speed      : positive for every stroke above "
              "V_c (speed scaling); no bound")
    else:
        print(f"min pocket entry speed      : {S.dn(min_pot, 6)} m/s "
              f"(a lower bound, rounded down)")
    print(f"cue ball after its last planned event: {S.tail_report(tails)}")
    print(f"cue ball to the end of its motion: {S.tail_end_report(tails)}")
    print(f"wall time                   : {time.time() - t0:.1f} s")
    print("\npieces (offsets from phi*, exact; each is certified on a domain "
          "of directions that contains phi* plus the piece):")
    for a, b, nt in done:
        print(f"  [{exact(a)}, {exact(b)}]  timing pairs {nt}")
    print(f"\nCERTIFIED: every stroke with direction in phi* + "
          f"[-{mp.nstr(dminus, 10)}, {mp.nstr(dplus, 10)}] and {vlabel} "
          f"realises the event list and pockets all {len(w['balls'])} "
          f"object balls.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
