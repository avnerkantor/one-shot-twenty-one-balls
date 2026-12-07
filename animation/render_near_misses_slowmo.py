"""
render_near_misses.py -- mark the near misses, and render a close-up inset
of the closest one.

Two passes over the per-ball film:

1. An extra Blender render of a narrow orthographic camera parked on the
   closest approach (the cue ball and b3, 2.21 mm apart at t = 2.4723 s).
   A magnified crop of the wide shot would show nothing: at 854 pixels
   across a 3.569 m table the gap is about half a pixel, so the
   information is not in those pixels to begin with. The inset is a
   second render, not an enlargement.

2. The screen position of every marked ball in the wide shot, so the
   compositing pass can ring them accurately.

This script renders and measures. It writes no final frames; the
compositing is done afterwards in Pillow.
"""

import bpy, json, math, os, sys
from bpy_extras.object_utils import world_to_camera_view

D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, D)
import model_sim as ms

cfg = json.load(open(os.path.join(D, "cluster_21.json")))
L, W, R, RHO = ms.L, ms.W, ms.R, ms.RHO
PHI, CUE0 = cfg["phi"], cfg["cue"]
timing = json.load(open(os.path.join(D, "slowmo_timing.json")))
TIMES = timing["times"]          # table time of each shot frame
FPS = timing["fps"]
N_PRE = 42
NAMES = ["cue"] + ["b%d" % i for i in range(1, 22)]

# the near misses measured from the simulation, gap between surfaces
NEAR = [
    {"pair": ("cue", "b3"),  "t": 2.4723, "gap_mm": 2.21,  "inset": True},
    {"pair": ("b15", "b17"), "t": 0.2550, "gap_mm": 4.98,  "inset": False},
    {"pair": ("b11", "b14"), "t": 0.1484, "gap_mm": 8.10,  "inset": False},
    {"pair": ("b17", "b19"), "t": 0.2229, "gap_mm": 8.53,  "inset": False},
]
MARK_FILM_HALF = 0.45            # seconds of film either side of the moment
INSET_FILM_HALF = 1.00

# ---------------- the simulation again, for positions ----------------
def run():
    bs = [ms.Ball(cfg["cue"][0], cfg["cue"][1], "cue")]
    for i, (x, y) in enumerate(cfg["balls"], start=1):
        bs.append(ms.Ball(x, y, "b%d" % i))
    ms.shoot(bs[0], cfg["v0"], cfg["phi"])
    s = ms.Simulator(bs, record_events=True)
    snaps = [(s.t, [(b.x, b.y, b.vx, b.vy, b.active) for b in bs])]
    n = 0
    while n < 6000 and s.t < 300.0:
        if not any(b.active and b._s >= ms.V_MIN for b in bs):
            break
        if not s.step():
            break
        snaps.append((s.t, [(b.x, b.y, b.vx, b.vy, b.active) for b in bs]))
        n += 1
    return s, snaps

sim, SNAPS = run()

def state_at(t):
    k = 0
    for i, (ts, _) in enumerate(SNAPS):
        if ts <= t + 1e-12:
            k = i
        else:
            break
    ts, st = SNAPS[k]
    dt = t - ts
    out = []
    for (x, y, vx, vy, act) in st:
        s = math.hypot(vx, vy)
        if act and s >= ms.V_MIN and dt > 0:
            tau = min(dt, s / ms.A)
            ux, uy = vx / s, vy / s
            x += vx * tau - 0.5 * ms.A * tau * tau * ux
            y += vy * tau - 0.5 * ms.A * tau * tau * uy
        out.append((x, y, act))
    return out

# which film frames each marking covers
def film_window(t_table, half):
    """The film frames within `half` seconds of film either side of a moment."""
    centre = min(range(len(TIMES)), key=lambda n: abs(TIMES[n] - t_table))
    lo = max(0, centre - int(half * FPS))
    hi = min(len(TIMES) - 1, centre + int(half * FPS))
    return centre, list(range(lo, hi + 1))

for ev in NEAR:
    ev["centre"], ev["frames"] = film_window(
        ev["t"], INSET_FILM_HALF if ev["inset"] else MARK_FILM_HALF)

# ---------------- scene, identical to the film ----------------
exec(compile(open(os.path.join(D, "render_film_perball.py")).read()
             .split("OUT = os.path.join(D,")[0]
             .split("# ---------------- scene ----------------")[1],
             "scene", "exec"))

# `balls`, `cam`, `sc`, `place_cue` now exist, with the film's camera
WIDE_RES = (854, 480)

# ---------------- pass 1: screen positions in the wide shot ----------------
positions = {}
sc.render.resolution_x, sc.render.resolution_y = WIDE_RES
for ev in NEAR:
    for n in ev["frames"]:
        t = TIMES[n]
        st = state_at(t)
        key = str(N_PRE + n)
        if key not in positions:
            positions[key] = {}
        for name in ev["pair"]:
            k = NAMES.index(name)
            x, y, active = st[k]
            if not active:
                continue
            balls[k].location = (x, y, ms.R)
            bpy.context.view_layer.update()
            co = world_to_camera_view(sc, cam, balls[k].matrix_world.translation)
            positions[key][name] = [co.x * WIDE_RES[0], (1 - co.y) * WIDE_RES[1]]
        # the ball radius in pixels, measured from the centre and the top
        k = NAMES.index(ev["pair"][0])
        top = world_to_camera_view(
            sc, cam, balls[k].matrix_world.translation + __import__("mathutils").Vector((0, 0, ms.R)))
        c = positions[key].get(ev["pair"][0])
        if c:
            positions[key]["_r"] = abs((1 - top.y) * WIDE_RES[1] - c[1])
json.dump(positions, open(os.path.join(D, "near_miss_screen_slowmo.json"), "w"))
print("screen positions for %d frames" % len(positions), flush=True)

# ---------------- pass 2: the close-up render ----------------
INSET = os.path.join(D, "frames3_inset")
os.makedirs(INSET, exist_ok=True)
INSET_RES = 420
INSET_WIDTH_M = 0.155                      # metres across the inset

ev = [e for e in NEAR if e["inset"]][0]
i0, i1 = NAMES.index(ev["pair"][0]), NAMES.index(ev["pair"][1])
st = state_at(ev["t"])
cx = 0.5 * (st[i0][0] + st[i1][0])
cy = 0.5 * (st[i0][1] + st[i1][1])

bpy.ops.object.camera_add(location=(cx, cy - 0.42, 0.34),
                          rotation=(math.radians(52), 0, 0))
close = bpy.context.object
close.data.type = 'ORTHO'
close.data.ortho_scale = INSET_WIDTH_M
close.location = (cx, cy - 0.42, 0.34)
sc.camera = close
sc.render.resolution_x = sc.render.resolution_y = INSET_RES

import time
t0 = time.time()
for idx, n in enumerate(ev["frames"]):
    path = os.path.join(INSET, "i_%04d.png" % (N_PRE + n))
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        continue
    t = TIMES[n]
    st = state_at(t)
    for k, b in enumerate(balls):
        x, y, active = st[k]
        b.location = (x, y, ms.R if active else -0.30)
    place_cue(0.0, visible=False)
    sc.render.filepath = path
    bpy.ops.render.render(write_still=True)
    if idx % 10 == 0:
        print("inset %d/%d  %.0fs" % (idx, len(ev["frames"]), time.time() - t0), flush=True)

json.dump({"event": {"pair": list(ev["pair"]), "t": ev["t"],
                     "gap_mm": ev["gap_mm"], "frames": [N_PRE + n for n in ev["frames"]],
                     "centre_frame": N_PRE + ev["centre"],
                     "width_m": INSET_WIDTH_M, "res": INSET_RES},
           "marks": [{"pair": list(e["pair"]), "t": e["t"], "gap_mm": e["gap_mm"],
                      "frames": [N_PRE + n for n in e["frames"]],
                      "centre_frame": N_PRE + e["centre"]} for e in NEAR]},
          open(os.path.join(D, "near_miss_plan_slowmo.json"), "w"))
print("inset done in %.0f s" % (time.time() - t0), flush=True)
