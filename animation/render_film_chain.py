"""
render_film_chain.py -- the chain witness of the Intelligencer paper.

This is configuration c* : the cue ball strikes all twenty-one object
balls itself, one after another, each on a thin cut. Its window of
directions is about 9.5e-43 radians wide, so the shot cannot be replayed
in ordinary double arithmetic at all: it pockets nine balls and then
wanders off. The positions here come from the 80-digit engine
(model_sim_mp.py) run on the exact binary values stored in
proof/witness_21.json, which is what the certifiers read. Converting
those values through a decimal string instead loses the clearance.

The trajectory is precomputed in witness21_run.json.
"""

import bpy, json, math, os, sys, time, subprocess

D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, D)
import model_sim as ms                      # only for the table constants

run = json.load(open(os.path.join(D, "witness21_run.json")))
SNAPS = [(t, [tuple(b) for b in st]) for t, st in run["snaps"]]
POTS = sorted(p[0] for p in run["pots"])
PHI, CUE0 = run["phi"], run["cue"]
L, W, R, RHO = ms.L, ms.W, ms.R, ms.RHO
NAMES = ["cue"] + ["b%d" % i for i in range(1, 22)]
T_END = POTS[-1] + 1.2
print("chain witness: %d events, %d pots, last at %.3f s" % (len(SNAPS) - 1, len(POTS), POTS[-1]), flush=True)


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


# the same variable slow motion as the film you kept
def smooth(a, b, x):
    if x <= a: return 0.0
    if x >= b: return 1.0
    u = (x - a) / (b - a)
    return 3 * u * u - 2 * u ** 3

def rate(t):
    return 0.25 + 0.25 * smooth(1.2, 1.6, t) + 0.50 * smooth(3.0, 3.6, t)

FPS = 30
times, t = [], 0.0
while t < T_END and len(times) < 2000:
    times.append(t)
    t += rate(t) / FPS
json.dump({"times": times, "fps": FPS, "pots": POTS},
          open(os.path.join(D, "chain_timing.json"), "w"))
print("film %.1f s, %d shot frames" % (len(times) / FPS, len(times)), flush=True)

# ---------------- scene, the same table, camera and lights as the other films ----------------
S0 = state_at(0.0)
exec(compile(open(os.path.join(D, "render_film_perball.py")).read()
             .split("OUT = os.path.join(D,")[0]
             .split("# ---------------- scene ----------------")[1],
             "scene", "exec"))

OUT = os.path.join(D, "frames5")
os.makedirs(OUT, exist_ok=True)

def render_to(n):
    p = os.path.join(OUT, "f_%04d.png" % n)
    if os.path.exists(p) and os.path.getsize(p) > 1000:
        return
    sc.render.filepath = p
    bpy.ops.render.render(write_still=True)

N_PRE = 42
t0 = time.time()
for n in range(N_PRE):
    u = n / (N_PRE - 1)
    if u < 0.30:   gap = 0.16
    elif u < 0.70: s = (u - 0.30) / 0.40; gap = 0.16 + 0.26 * (3 * s * s - 2 * s ** 3)
    else:          s = (u - 0.70) / 0.30; gap = 0.42 * (1 - s) ** 2
    place_cue(gap)
    for k, b in enumerate(balls):
        b.location = (S0[k][0], S0[k][1], R)
        b.rotation_euler = (0, 0, 0)
    render_to(n)
    if n % 15 == 0:
        print("pre %d/%d %.0fs" % (n, N_PRE, time.time() - t0), flush=True)

prev_xy = [(S0[k][0], S0[k][1]) for k in range(len(NAMES))]
rot = [[0.0, 0.0] for _ in NAMES]
drop_t = [None] * len(NAMES)
for n, t in enumerate(times):
    st = state_at(t)
    place_cue(-min(t, 0.10) * 2.2, visible=(t < 0.30))
    for k, b in enumerate(balls):
        x, y, active = st[k]
        dx, dy = x - prev_xy[k][0], y - prev_xy[k][1]
        dist = math.hypot(dx, dy)
        if dist > 1e-9:
            a = dist / R
            rot[k][0] += a * (dy / dist); rot[k][1] += -a * (dx / dist)
        if active:
            z = R
        else:
            if drop_t[k] is None:
                drop_t[k] = t
            z = max(R - 4.9 * (t - drop_t[k]) ** 2, -0.26)
        b.location = (x, y, z)
        b.rotation_euler = (rot[k][0], rot[k][1], 0.0)
        prev_xy[k] = (x, y)
    render_to(N_PRE + n)
    if n % 25 == 0:
        print("shot %d/%d  %.0fs" % (n, len(times), time.time() - t0), flush=True)

print("frames done in %.0f s" % (time.time() - t0), flush=True)
import imageio_ffmpeg
ff = imageio_ffmpeg.get_ffmpeg_exe()
subprocess.run([ff, "-y", "-framerate", str(FPS), "-i", os.path.join(OUT, "f_%04d.png"),
                "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18",
                os.path.join(D, "snooker_21_chain_raw.mp4")], check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print("done", flush=True)
