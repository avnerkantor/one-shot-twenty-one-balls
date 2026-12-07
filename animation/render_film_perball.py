"""
render_film_perball.py -- one second of film for each ball that falls.

The pace is set by the result itself: between one pot and the next the
film runs at whatever rate turns that gap into about one second of
screen time, so every capture gets its own beat. The rate is clamped so
that a pair of near-simultaneous pots does not stretch into a second of
nothing, and so that a long quiet gap never runs slower than real time.

The mapping from film time to table time is a monotone cubic (PCHIP)
through those knots, so the speed changes smoothly rather than jumping
at every pot.
"""

import bpy, json, math, os, sys, time, subprocess
import numpy as np
from scipy.interpolate import PchipInterpolator

D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, D)
import model_sim as ms

cfg = json.load(open(os.path.join(D, "cluster_21.json")))
L, W, R, RHO = ms.L, ms.W, ms.R, ms.RHO
PHI, CUE0 = cfg["phi"], cfg["cue"]
NAMES = ["cue"] + ["b%d" % i for i in range(1, 22)]

# ---------------- run the paper's simulator ----------------
def run():
    bs = [ms.Ball(CUE0[0], CUE0[1], "cue")]
    for i, (x, y) in enumerate(cfg["balls"], start=1):
        bs.append(ms.Ball(x, y, "b%d" % i))
    ms.shoot(bs[0], cfg["v0"], PHI)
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
POTS = sorted(t for t, _, _, _ in sim.pocketed)
T_END = POTS[-1] + 1.4
print("pocketed %d, last at %.3f s" % (len(POTS), POTS[-1]), flush=True)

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
            ux_, uy_ = vx / s, vy / s
            x += vx * tau - 0.5 * ms.A * tau * tau * ux_
            y += vy * tau - 0.5 * ms.A * tau * tau * uy_
        out.append((x, y, act))
    return out

# ---------------- a second a ball ----------------
SECONDS_PER_BALL = 1.0
RATE_MIN, RATE_MAX = 0.10, 1.0          # never slower than 1/10, never faster than real time
FPS = 30

film_knots, table_knots = [0.0], [0.0]
prev = 0.0
for p in POTS:
    delta = p - prev
    rate = min(max(delta / SECONDS_PER_BALL, RATE_MIN), RATE_MAX)
    film_knots.append(film_knots[-1] + delta / rate)
    table_knots.append(p)
    prev = p
film_knots.append(film_knots[-1] + (T_END - prev))      # the tail, in real time
table_knots.append(T_END)

warp = PchipInterpolator(np.array(film_knots), np.array(table_knots))
n_shot = int(film_knots[-1] * FPS) + 1
times = [float(warp(min(i / FPS, film_knots[-1]))) for i in range(n_shot)]
print("film %.1f s, %d frames; %.2f s of film per ball on average"
      % (film_knots[-1], n_shot, film_knots[-2] / len(POTS)), flush=True)
json.dump({"film_knots": film_knots, "table_knots": table_knots,
           "times": times, "fps": FPS, "pots": POTS},
          open(os.path.join(D, "perball_timing.json"), "w"))

# ---------------- scene ----------------
for coll in (bpy.data.objects, bpy.data.meshes, bpy.data.materials,
             bpy.data.lights, bpy.data.cameras):
    for item in list(coll):
        coll.remove(item)

def pbsdf(name, color, rough, spec=0.5, coat=0.0, sheen=0.0):
    m = bpy.data.materials.new(name); m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = (*color, 1.0)
    b.inputs["Roughness"].default_value = rough
    for key, val in (("Specular IOR Level", spec), ("Coat Weight", coat),
                     ("Sheen Weight", sheen)):
        if key in b.inputs:
            b.inputs[key].default_value = val
    return m

cloth = pbsdf("Cloth", (0.016, 0.125, 0.055), 0.95, spec=0.12, sheen=0.5)
wood  = pbsdf("Wood",  (0.105, 0.032, 0.013), 0.28, spec=0.6, coat=0.6)
dark  = pbsdf("Hole",  (0.003, 0.003, 0.003), 0.95)
floor = pbsdf("Floor", (0.055, 0.050, 0.045), 0.9)
shaft = pbsdf("Shaft", (0.52, 0.34, 0.15), 0.25, spec=0.6, coat=0.7)
buttm = pbsdf("Butt",  (0.060, 0.022, 0.009), 0.30, spec=0.6, coat=0.7)
tipm  = pbsdf("Tip",   (0.05, 0.10, 0.30), 0.75)
BALL = {"white":(0.95,0.94,0.89), "red":(0.52,0.012,0.010), "yellow":(0.75,0.55,0.02),
        "green":(0.010,0.20,0.055), "brown":(0.19,0.082,0.022), "blue":(0.012,0.055,0.42),
        "pink":(0.80,0.30,0.34), "black":(0.012,0.012,0.012)}
mats = {k: pbsdf("B_"+k, v, 0.06, spec=0.85, coat=1.0) for k, v in BALL.items()}

def box(cx, cy, cz, hx, hy, hz, mat):
    bpy.ops.mesh.primitive_cube_add(size=2, location=(cx, cy, cz))
    o = bpy.context.object; o.scale = (hx, hy, hz)
    bpy.ops.object.transform_apply(scale=True); o.data.materials.append(mat)
    return o

CH, CW, RW = 0.0365, 0.042, 0.085
OUTE = CW + RW
bpy.ops.mesh.primitive_plane_add(size=30, location=(L/2, W/2, -0.78))
bpy.context.object.data.materials.append(floor)
box(L/2, W/2, -0.012, L/2+OUTE, W/2+OUTE, 0.012, cloth)
box(L/2, W/2, -0.055, L/2+OUTE, W/2+OUTE, 0.032, wood)
for sx in (0.40, L-0.40):
    for sy in (0.22, W-0.22):
        box(sx, sy, -0.44, 0.055, 0.055, 0.345, wood)
for (cx, cy, hx, hy) in ((L/2, -CW/2, L/2, CW/2), (L/2, W+CW/2, L/2, CW/2),
                         (-CW/2, W/2, CW/2, W/2), (L+CW/2, W/2, CW/2, W/2)):
    box(cx, cy, CH/2, hx, hy, CH/2, cloth)
for (cx, cy, hx, hy) in ((L/2, -CW-RW/2, L/2+OUTE, RW/2), (L/2, W+CW+RW/2, L/2+OUTE, RW/2),
                         (-CW-RW/2, W/2, RW/2, W/2+OUTE), (L+CW+RW/2, W/2, RW/2, W/2+OUTE)):
    box(cx, cy, CH/2+0.004, hx, hy, CH/2+0.004, wood)
for (px, py) in ms.POCKETS:
    bpy.ops.mesh.primitive_cylinder_add(radius=RHO, depth=0.30,
                                        location=(px, py, -0.145), vertices=56)
    bpy.context.object.data.materials.append(dark)

order = ["white"] + ["red"]*15 + ["yellow","green","brown","blue","pink","black"]
S0 = state_at(0.0)
balls = []
for k, name in enumerate(NAMES):
    x, y, _ = S0[k]
    bpy.ops.mesh.primitive_uv_sphere_add(radius=R, segments=48, ring_count=24,
                                         location=(x, y, R))
    o = bpy.context.object; o.name = name
    bpy.ops.object.shade_smooth(); o.data.materials.append(mats[order[k]])
    balls.append(o)

CUE_LEN, EL = 1.45, 0.085
# u points from the butt to the tip: forward and downward, so the butt rises
# clear of the cushion and the rail behind the ball
ux, uy, uz = math.cos(EL)*math.cos(PHI), math.cos(EL)*math.sin(PHI), -math.sin(EL)
parts = []
for (zoff, length, rad, mat) in ((0.0, 0.013, 0.0078, tipm),
                                 (0.013, 0.80, 0.0082, shaft),
                                 (0.813, CUE_LEN-0.813, 0.0130, buttm)):
    bpy.ops.mesh.primitive_cylinder_add(radius=rad, depth=length,
                                        location=(0,0,0), vertices=28)
    o = bpy.context.object; o.data.materials.append(mat)
    parts.append((o, zoff + length/2))

def place_cue(gap, visible=True):
    tx, ty = CUE0[0] - (R+gap)*ux, CUE0[1] - (R+gap)*uy
    tz = R - (R+gap)*uz + 0.004
    for o, back in parts:
        o.location = (tx - back*ux, ty - back*uy, tz - back*uz)
        o.rotation_euler = (0.0, math.pi/2 + EL, PHI)
        o.hide_render = not visible

for lx in (L*0.26, L*0.74):
    bpy.ops.object.light_add(type='AREA', location=(lx, W/2, 1.55))
    lt = bpy.context.object; lt.data.energy = 180; lt.data.size = 1.3
    lt.data.shape = 'SQUARE'
world = bpy.data.worlds.new("W"); bpy.context.scene.world = world
world.use_nodes = True
world.node_tree.nodes["Background"].inputs[0].default_value = (0.04, 0.042, 0.05, 1)
world.node_tree.nodes["Background"].inputs[1].default_value = 0.5
bpy.ops.object.camera_add(location=(L/2, -2.95, 2.35), rotation=(math.radians(59), 0, 0))
cam = bpy.context.object; cam.data.lens = 40
sc = bpy.context.scene; sc.camera = cam
sc.render.engine = 'CYCLES'; sc.cycles.device = 'CPU'
sc.cycles.use_adaptive_sampling = True; sc.cycles.adaptive_threshold = 0.15
sc.cycles.samples = 20; sc.cycles.use_denoising = True; sc.cycles.max_bounces = 4
sc.render.resolution_x, sc.render.resolution_y = 854, 480
sc.render.image_settings.file_format = 'PNG'
sc.view_settings.view_transform = 'Standard'; sc.view_settings.exposure = -0.4

OUT = os.path.join(D, "frames4"); os.makedirs(OUT, exist_ok=True)
def render_to(n):
    p = os.path.join(OUT, "f_%04d.png" % n)
    if os.path.exists(p) and os.path.getsize(p) > 1000:
        return
    sc.render.filepath = p
    bpy.ops.render.render(write_still=True)

N_PRE = 42
t0 = time.time()
for n in range(N_PRE):
    u = n/(N_PRE-1)
    if u < 0.30:   gap = 0.16
    elif u < 0.70: s = (u-0.30)/0.40; gap = 0.16 + 0.26*(3*s*s - 2*s**3)
    else:          s = (u-0.70)/0.30; gap = 0.42*(1-s)**2
    place_cue(gap)
    for k, b in enumerate(balls):
        b.location = (S0[k][0], S0[k][1], R); b.rotation_euler = (0, 0, 0)
    render_to(n)
    if n % 15 == 0:
        print("pre %d/%d %.0fs" % (n, N_PRE, time.time()-t0), flush=True)

prev_xy = [(S0[k][0], S0[k][1]) for k in range(len(NAMES))]
rot = [[0.0, 0.0] for _ in NAMES]
drop_t = [None]*len(NAMES)
for n, t in enumerate(times):
    st = state_at(t)
    place_cue(-min(t, 0.10)*2.2, visible=(t < 0.30))
    for k, b in enumerate(balls):
        x, y, active = st[k]
        dx, dy = x - prev_xy[k][0], y - prev_xy[k][1]
        dist = math.hypot(dx, dy)
        if dist > 1e-9:
            a = dist/R
            rot[k][0] += a*(dy/dist); rot[k][1] += -a*(dx/dist)
        if active:
            z = R
        else:
            if drop_t[k] is None:
                drop_t[k] = t
            z = max(R - 4.9*(t-drop_t[k])**2, -0.26)
        b.location = (x, y, z); b.rotation_euler = (rot[k][0], rot[k][1], 0.0)
        prev_xy[k] = (x, y)
    render_to(N_PRE + n)
    if n % 25 == 0:
        print("shot %d/%d  %.0fs" % (n, len(times), time.time()-t0), flush=True)

print("frames done in %.0f s" % (time.time()-t0), flush=True)
import imageio_ffmpeg
ff = imageio_ffmpeg.get_ffmpeg_exe()
subprocess.run([ff, "-y", "-framerate", str(FPS), "-i", os.path.join(OUT, "f_%04d.png"),
                "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18",
                os.path.join(D, "snooker_21_perball_raw.mp4")], check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print("done", flush=True)
