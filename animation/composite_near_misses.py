"""
composite_near_misses.py -- captions, near-miss rings and the close-up inset.

Reads the rendered wide frames in frames4/, the close-up frames in
frames4_inset/, and the measurements in near_miss_plan.json and
near_miss_screen.json. Writes frames4_ov/ and encodes the film.
"""

import glob, json, math, os, subprocess, sys
from PIL import Image, ImageDraw, ImageFont

D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, D)
import model_sim as ms

cfg = json.load(open(os.path.join(D, "cluster_21.json")))
timing = json.load(open(os.path.join(D, "perball_timing.json")))
plan = json.load(open(os.path.join(D, "near_miss_plan.json")))
screen = json.load(open(os.path.join(D, "near_miss_screen.json")))

TIMES, FPS = timing["times"], timing["fps"]
POTS = sorted(timing["pots"])
N_PRE = 42
frame_t = [None] * N_PRE + TIMES

FONT = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
F_BIG, F_MID, F_SML = (ImageFont.truetype(FONT, 34), ImageFont.truetype(FONT, 21),
                       ImageFont.truetype(FONT, 15))
F_TINY = ImageFont.truetype(FONT, 13)

AMBER = (216, 166, 87)
WHITE = (255, 255, 255)
GREY = (150, 160, 172)


def shadow(d, xy, text, font, fill):
    x, y = xy
    d.text((x + 1.5, y + 1.5), text, font=font, fill=(0, 0, 0, 170))
    d.text((x, y), text, font=font, fill=fill)


def rate_at(n):
    """Playback rate of frame n, from the film's own time mapping."""
    if n < N_PRE + 1:
        return None
    a, b = frame_t[n - 1], frame_t[n]
    if a is None or b is None:
        return None
    return (b - a) * FPS


def fade(n, frames, centre):
    """1 at the moment itself, tapering to 0 at the ends of the window."""
    if n not in frames:
        return 0.0
    span = max(centre - frames[0], frames[-1] - centre, 1)
    u = abs(n - centre) / span
    return max(0.0, 1.0 - u ** 2)


inset_ev = plan["event"]
inset_frames = set(inset_ev["frames"])

OUT = os.path.join(D, "frames4_ov")
os.makedirs(OUT, exist_ok=True)
files = sorted(glob.glob(os.path.join(D, "frames4", "f_*.png")))
print("compositing", len(files), "frames")

for n, path in enumerate(files):
    im = Image.open(path).convert("RGB")
    W_, H_ = im.size
    d = ImageDraw.Draw(im, "RGBA")
    t = frame_t[n] if n < len(frame_t) else None

    # ---- the near-miss rings ----
    for mark in plan["marks"]:
        a = fade(n, mark["frames"], mark["centre_frame"])
        if a <= 0.01:
            continue
        pos = screen.get(str(n), {})
        pts = [pos.get(name) for name in mark["pair"]]
        if not all(pts):
            continue
        r = pos.get("_r", 7) * 1.9
        alpha = int(235 * a)
        for (px, py) in pts:
            d.ellipse([px - r, py - r, px + r, py + r],
                      outline=(*AMBER, alpha), width=2)
        (x1, y1), (x2, y2) = pts
        d.line([x1, y1, x2, y2], fill=(*AMBER, int(alpha * 0.5)), width=1)
        label = "%s · %s   %.2f mm apart" % (mark["pair"][0], mark["pair"][1],
                                             mark["gap_mm"])
        lx, ly = (x1 + x2) / 2, min(y1, y2) - r - 20
        shadow(d, (lx - 70, ly), label, F_TINY, (*AMBER, alpha)[:3])

    # ---- the close-up inset ----
    if n in inset_frames:
        ip = os.path.join(D, "frames4_inset", "i_%04d.png" % n)
        if os.path.exists(ip):
            a = fade(n, inset_ev["frames"], inset_ev["centre_frame"])
            side = 212
            ins = Image.open(ip).convert("RGB").resize((side, side), Image.LANCZOS)
            x0, y0 = W_ - side - 18, 18
            im.paste(ins, (x0, y0))
            d = ImageDraw.Draw(im, "RGBA")
            d.rectangle([x0 - 1, y0 - 1, x0 + side, y0 + side],
                        outline=(*AMBER, 220), width=2)
            # how much bigger a millimetre is in the inset than in the wide shot
            magnification = (side / inset_ev["width_m"]) / (W_ / ms.L)
            shadow(d, (x0, y0 + side + 5),
                   "closest approach: %.2f mm" % inset_ev["gap_mm"], F_TINY, AMBER)
            shadow(d, (x0, y0 + side + 22),
                   "%s and %s, %.1f x magnified" % (inset_ev["pair"][0],
                                                    inset_ev["pair"][1],
                                                    magnification),
                   F_TINY, GREY)

    # ---- the clock and the counter ----
    if t is None:
        shadow(d, (26, 22), "0.00 s", F_BIG, WHITE)
        shadow(d, (26, 62), "0 / 21 potted", F_MID, AMBER)
        shadow(d, (26, 90), "the stroke", F_SML, GREY)
    else:
        potted = sum(1 for p in POTS if p <= t + 1e-9)
        shadow(d, (26, 22), "%.2f s" % t, F_BIG, WHITE)
        shadow(d, (26, 62), "%d / 21 potted" % potted, F_MID, AMBER)
        r = rate_at(n)
        if r is not None:
            lab = ("real time" if r > 0.93
                   else "slow motion, %d%% speed" % max(1, round(r * 100)))
            shadow(d, (26, 90), lab, F_SML, GREY)

    im.save(os.path.join(OUT, "f_%04d.png" % n))
    if n % 100 == 0:
        print("  %d/%d" % (n, len(files)), flush=True)

import imageio_ffmpeg
ff = imageio_ffmpeg.get_ffmpeg_exe()
mp4 = os.path.join(D, "snooker_21_perball.mp4")
subprocess.run([ff, "-y", "-framerate", str(FPS), "-i", os.path.join(OUT, "f_%04d.png"),
                "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", mp4],
               check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print("wrote %s, %.1f MB, %d frames, %.1f s"
      % (os.path.basename(mp4), os.path.getsize(mp4) / 1e6, len(files), len(files) / FPS))
