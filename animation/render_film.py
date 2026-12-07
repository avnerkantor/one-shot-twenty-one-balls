
import bpy, json, math, os, time, subprocess, glob

D = os.path.dirname(os.path.abspath(__file__)) if "__file__" in dir() else os.getcwd()
d = json.load(open(os.path.join(D, "snooker_21_trajectories.json")))
L, W, R = d["table"]["L"], d["table"]["W"], d["table"]["R"]
RHO = d["table"]["pocket_radius"]
FRAMES, NAMES = d["frames"], d["names"]

for coll in (bpy.data.objects, bpy.data.meshes, bpy.data.materials, bpy.data.lights, bpy.data.cameras):
    for item in list(coll): coll.remove(item)

def pbsdf(name, color, rough, spec=0.5, coat=0.0, sheen=0.0):
    m = bpy.data.materials.new(name); m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = (*color, 1.0)
    b.inputs["Roughness"].default_value = rough
    for key, val in (("Specular IOR Level", spec), ("Coat Weight", coat), ("Sheen Weight", sheen)):
        if key in b.inputs: b.inputs[key].default_value = val
    return m

cloth = pbsdf("Cloth", (0.016, 0.125, 0.055), 0.95, spec=0.12, sheen=0.5)
wood  = pbsdf("Wood",  (0.105, 0.032, 0.013), 0.28, spec=0.6, coat=0.6)
dark  = pbsdf("Hole",  (0.003, 0.003, 0.003), 0.95)
floor = pbsdf("Floor", (0.055, 0.050, 0.045), 0.9)
BALL = {"white":(0.95,0.94,0.89), "red":(0.52,0.012,0.010), "yellow":(0.75,0.55,0.02),
        "green":(0.010,0.20,0.055), "brown":(0.19,0.082,0.022), "blue":(0.012,0.055,0.42),
        "pink":(0.80,0.30,0.34), "black":(0.012,0.012,0.012)}
mats = {k: pbsdf("B_"+k, v, 0.06, spec=0.85, coat=1.0) for k, v in BALL.items()}

def box(cx, cy, cz, hx, hy, hz, mat):
    bpy.ops.mesh.primitive_cube_add(size=2, location=(cx, cy, cz))
    o = bpy.context.object; o.scale = (hx, hy, hz)
    bpy.ops.object.transform_apply(scale=True); o.data.materials.append(mat); return o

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
for (px, py) in d["table"]["pockets"]:
    bpy.ops.mesh.primitive_cylinder_add(radius=RHO, depth=0.30, location=(px, py, -0.145), vertices=56)
    bpy.context.object.data.materials.append(dark)

order = ["white"] + ["red"]*15 + ["yellow","green","brown","blue","pink","black"]
balls = []
for k, name in enumerate(NAMES):
    x, y, _ = FRAMES[0]["balls"][k]
    bpy.ops.mesh.primitive_uv_sphere_add(radius=R, segments=48, ring_count=24, location=(x, y, R))
    o = bpy.context.object; o.name = name
    bpy.ops.object.shade_smooth(); o.data.materials.append(mats[order[k]])
    balls.append(o)

for lx in (L*0.26, L*0.74):
    bpy.ops.object.light_add(type='AREA', location=(lx, W/2, 1.55))
    lt = bpy.context.object; lt.data.energy = 180; lt.data.size = 1.3; lt.data.shape = 'SQUARE'
world = bpy.data.worlds.new("W"); bpy.context.scene.world = world
world.use_nodes = True
world.node_tree.nodes["Background"].inputs[0].default_value = (0.04, 0.042, 0.05, 1)
world.node_tree.nodes["Background"].inputs[1].default_value = 0.5

bpy.ops.object.camera_add(location=(L/2, -2.95, 2.35), rotation=(math.radians(59), 0, 0))
cam = bpy.context.object; cam.data.lens = 40
sc = bpy.context.scene; sc.camera = cam
sc.render.engine = 'CYCLES'; sc.cycles.device = 'CPU'
sc.cycles.use_adaptive_sampling = True; sc.cycles.adaptive_threshold = 0.12
sc.cycles.samples = 24; sc.cycles.use_denoising = True; sc.cycles.max_bounces = 4
sc.render.resolution_x, sc.render.resolution_y = 854, 480
sc.render.image_settings.file_format = 'PNG'
sc.view_settings.view_transform = 'Standard'; sc.view_settings.exposure = -0.4

STEP = 2
OUT = os.path.join(D, "frames"); os.makedirs(OUT, exist_ok=True)
sel = list(range(0, len(FRAMES), STEP))
prev = [(FRAMES[0]["balls"][k][0], FRAMES[0]["balls"][k][1]) for k in range(len(NAMES))]
rot = [[0.0, 0.0] for _ in NAMES]; drop_t = [None]*len(NAMES)
t0 = time.time()
for n, fi in enumerate(sel):
    fr = FRAMES[fi]; t = fr["t"]
    for k, b in enumerate(balls):
        x, y, active = fr["balls"][k]
        dx, dy = x - prev[k][0], y - prev[k][1]; dist = math.hypot(dx, dy)
        if dist > 1e-9:
            a = dist / R; rot[k][0] += a*(dy/dist); rot[k][1] += -a*(dx/dist)
        if active: z = R
        else:
            if drop_t[k] is None: drop_t[k] = t
            z = max(R - 4.9*(t-drop_t[k])**2, -0.26)
        b.location = (x, y, z); b.rotation_euler = (rot[k][0], rot[k][1], 0.0)
        prev[k] = (x, y)
    path = os.path.join(OUT, "f_%04d.png" % n)
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        continue                                   # resume: keep finished frames
    sc.render.filepath = path
    bpy.ops.render.render(write_still=True)
    if n % 15 == 0:
        el = time.time()-t0
        print("frame %d/%d  %.0fs elapsed" % (n, len(sel), el), flush=True)

print("frames done in %.0f s" % (time.time()-t0), flush=True)
import imageio_ffmpeg
ff = imageio_ffmpeg.get_ffmpeg_exe()
subprocess.run([ff, "-y", "-framerate", "30", "-i", os.path.join(OUT, "f_%04d.png"),
                "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18",
                os.path.join(D, "snooker_21_clearance.mp4")], check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print("mp4 MB: %.1f" % (os.path.getsize(os.path.join(D, "snooker_21_clearance.mp4"))/1e6))
