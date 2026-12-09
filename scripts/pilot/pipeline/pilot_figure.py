"""Calibration set figure: how the calibration perturbations are chosen, as an SVG schematic exported to PNG (600 dpi) and PDF.
Rows: split-half replicates, panel response magnitude, ranking and choice, reproducible perturbations. Marks are schematic, counts in d from numbers.json.
Canvas units: 10 per mm, 180 mm wide.
Usage: python3 pilot_figure.py SUMMARY_DIR OUT_DIR"""
import json, os, random, subprocess, sys

N = json.load(open(os.path.join(sys.argv[1], "numbers.json")))
F = sys.argv[2]
W = 1800
INK, GREY, LINE, EMPTY = "#111111", "#8C96A8", "#DCE1EA", "#EEF0F4"
BLUE, RED, GREEN, PURPLE, ORANGE, CYAN, PINK = "#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", "#19D3F3", "#FF6692"
FONT = "Arial, Helvetica, sans-serif"
# viewBox crop: x from X0, width VW, drawn 180 mm wide; 1 pt = 3.528 units at 1800
X0, VW = 440, 1360
TMIN, TMAX = 22, 31          # 8.2 and 11.6 pt at final size
NOTE = "#595959"            # grey text, contrast 7:1 on white
svg = []
add = svg.append


def text(x, y, s, size=26, weight="normal", anchor="start", fill=INK):
    size = min(max(size, TMIN), TMAX)
    fill = fill if fill == 'white' else (NOTE if fill in (GREY, NOTE) else INK)
    add(f"<text x='{x:.1f}' y='{y:.1f}' font-family='{FONT}' font-size='{size}' font-weight='{weight}' "
        f"text-anchor='{anchor}' fill='{fill}'>{s}</text>")


def line(x1, y1, x2, y2, col=INK, w=3, dash=None, head=False):
    d = f" stroke-dasharray='{dash}'" if dash else ""
    h = " marker-end='url(#ah)'" if head else ""
    add(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{col}' stroke-width='{w}'{d}{h}/>")


def rect(x, y, w, h, fill, op=1.0, stroke=None, dash=None, sw=2.5):
    s = f" stroke='{stroke}' stroke-width='{sw}'" if stroke else ""
    d = f" stroke-dasharray='{dash}'" if dash else ""
    add(f"<rect x='{x:.1f}' y='{y:.1f}' width='{w:.1f}' height='{h:.1f}' fill='{fill}' fill-opacity='{op}'{s}{d}/>")


def circle(cx, cy, r, fill, op=1.0, stroke=None, sw=2.5):
    s = f" stroke='{stroke}' stroke-width='{sw}'" if stroke else ""
    add(f"<circle cx='{cx:.1f}' cy='{cy:.1f}' r='{r:.1f}' fill='{fill}' fill-opacity='{op}'{s}/>")


def heat(x, y, n, col, val, s=13, gap=2, m=None):
    for r in range(n):
        for c in range(m or n):
            v = val(r, c)
            rect(x + c * (s + gap), y + r * (s + gap), s, s, col if v is not None else EMPTY, v if v is not None else 1)


def bars(x, y0, vals, col, w=14, gap=6, scale=60, op=0.85):
    """signed bars from the baseline y0"""
    for i, v in enumerate(vals):
        h = abs(v) * scale
        rect(x + i * (w + gap), y0 - h if v > 0 else y0, w, max(h, 1.5), col, op)
    line(x - 4, y0, x + len(vals) * (w + gap) - gap + 4, y0, INK, 2)


def arrow(x1, y, x2):
    line(x1, y, x2, y, GREY, 4, head=True)


def mix(a, b, t):
    pa = [int(a[i:i + 2], 16) for i in (1, 3, 5)]; pb = [int(b[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(p + (q - p) * t):02X}" for p, q in zip(pa, pb))


def start():
    add("<svg xmlns='http://www.w3.org/2000/svg' width='180mm' height='@HMM@mm' viewBox='@X0@ 0 @VW@ @H@'>")
    add(f"<defs><marker id='ah' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='4' markerHeight='4' orient='auto'>"
        f"<path d='M0,0 L10,5 L0,10 Z' fill='{GREY}'/></marker></defs>")
    add("<rect width='1800' height='@H@' fill='white'/>")


C1, C2 = 40, 520


def frames(RH):
    Y = [40]
    for h in RH:
        Y.append(Y[-1] + h)
    return Y


def row_frame(Y, RH, k, col, title, lines_):
    y = Y[k]
    text(C2 - 62, y + 48, title.split()[0], 31, "bold")
    if k:
        line(C2 - 62, y, W - 40, y, LINE, 2)
    return y


def finish(Y, name):
    y_end = Y[-1] + 10
    add("</svg>")
    Hf = y_end + 10
    out = "\n".join(svg).replace("@HMM@", f"{Hf / VW * 180:.1f}").replace("@X0@", str(X0)).replace("@VW@", str(VW)).replace("@H@", str(Hf))
    os.makedirs(F, exist_ok=True)
    p = os.path.join(F, name + ".svg")
    open(p, "w").write(out + "\n")
    subprocess.run(["rsvg-convert", "-w", str(round(180 / 25.4 * 600)), "-b", "white", "-o", os.path.join(F, name + ".png"), p], check=True)
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", os.path.join(F, name + ".pdf"), p], check=True)
    print("wrote", p)


start()
RH = [300, 300, 340, 360]
Y = frames(RH)

# ---------------------------------------------------------------- a halves
y = row_frame(Y, RH, 0, RED, "a  Split-half replicates", ["Every perturbation of the", "test dataset, targeted", "readout of the panel genes", "Its cells split into", "replicates A and B"])
rnd = random.Random(5)
pts = [(rnd.uniform(-1, 1), rnd.uniform(-1, 1)) for _ in range(60)]
pts = [p for p in pts if p[0] ** 2 + p[1] ** 2 < 1][:22]
cx, cy = C2 + 110, y + 150
for i, (a, b) in enumerate(pts):
    circle(cx + a * 85, cy + b * 75, 11, GREY, 0.55)
text(cx, y + 270, "cells of one perturbation", 23, anchor="middle")
line(C2 + 230, cy - 10, C2 + 320, cy - 55, GREY, 4, head=True)
line(C2 + 230, cy + 10, C2 + 320, cy + 55, GREY, 4, head=True)
for k, (col, op, lab) in enumerate(((RED, 0.85, "replicate A"), (INK, 0.55, "replicate B"))):
    yy = cy - 62 + k * 124
    for i, (a, b) in enumerate(pts[k::2]):
        circle(C2 + 380 + a * 50, yy + b * 30, 9, col, op)
    text(C2 + 450, yy + 9, lab, 25, "bold", fill=col)
    arrow(C2 + 615, yy, C2 + 680)
    prof = [0.9, -0.4, 0.6, 0.2, -0.8, 0.3, 0.7, -0.2, 0.5, -0.6]
    prof = [v + (0.15 * rnd.uniform(-1, 1) if k else 0) for v in prof]
    bars(C2 + 700, yy, prof, col, w=16, gap=8, scale=38, op=op + 0.1)
text(C2 + 960, cy - 70, "panel z-scores", 24)
text(C2 + 960, cy - 40, "of replicate A", 24, fill=RED)
text(C2 + 960, cy + 54, "panel z-scores", 24)
text(C2 + 960, cy + 84, "of replicate B", 24)

# ---------------------------------------------------------------- b panel strength
y = row_frame(Y, RH, 1, BLUE, "b  Panel response magnitude", ["Panel z-scores of replicate A,", "each squared, then added up", "One number per", "perturbation"])
vals = [0.9, -0.4, 0.6, 0.2, -0.8, 0.3, 0.7, -0.2, 0.5, -0.6]
base = y + 200
text(C2 + 20, y + 50, "replicate A", 25, "bold", fill=RED)
bars(C2 + 20, base - 30, vals, RED, w=16, gap=8, scale=70, op=0.95)
text(C2 + 20, y + 270, "panel genes", 23)
arrow(C2 + 290, base - 40, C2 + 380)
text(C2 + 335, base - 60, "square", 24, anchor="middle")
sq = [v * v for v in vals]
bars(C2 + 420, base, sq, BLUE, w=16, gap=8, scale=120, op=0.9)
text(C2 + 420, y + 270, "squared", 23, fill=BLUE)
arrow(C2 + 690, base - 40, C2 + 780)
text(C2 + 735, base - 60, "add up", 24, anchor="middle")
yy = base
for k, v in enumerate(sq):
    h = v * 42
    rect(C2 + 830, yy - h, 50, h, BLUE, 0.45 + 0.5 * (k % 2), "white", sw=1.5)
    yy -= h
line(C2 + 815, base, C2 + 895, base, INK, 2)
text(C2 + 920, yy + 30, "panel response", 25, "bold", fill=BLUE)
text(C2 + 920, yy + 60, "magnitude", 25, "bold", fill=BLUE)
text(C2 + 920, yy + 90, "of the perturbation", 24)

# ---------------------------------------------------------------- c ranking
y = row_frame(Y, RH, 2, GREEN, "c  Calibration set", ["Rank by panel response", "magnitude", "Skip perturbations whose", "target gene is in the test split", "Top n sequenced whole", "transcriptome: the calibration", "set"])
rnd = random.Random(11)
st_ = sorted((rnd.random() ** 1.6 for _ in range(24)), reverse=True)
test = {1, 5, 9, 14, 19}
NP = 6
bx, by = C2 + 20, y + 270
picked = 0
for i, v in enumerate(st_):
    h = 20 + 175 * v
    x = bx + i * 30
    if i in test:
        rect(x, by - h, 21, h, "none", 1, GREY, "5 4", 2)
    elif picked < NP:
        rect(x, by - h, 21, h, GREEN, 0.9); picked += 1
        last_pick = x
    else:
        rect(x, by - h, 21, h, GREY, 0.4)
line(bx - 6, by, bx + 24 * 30, by, INK, 2.5)
text(bx, by + 32, "perturbations of the test dataset, ranked by panel response magnitude", 23)
line(bx, y + 62, last_pick + 21, y + 62, GREEN, 3)
line(bx, y + 56, bx, y + 68, GREEN, 3); line(last_pick + 21, y + 56, last_pick + 21, y + 68, GREEN, 3)
text(bx, y + 50, "top n", 24, "bold", fill=GREEN)
lx = C2 + 780
rect(lx, y + 60, 22, 22, GREEN, 0.9); text(lx + 34, y + 79, "calibration set", 24, fill=GREEN)
rect(lx, y + 100, 22, 22, "none", 1, GREY, "5 4", 2); text(lx + 34, y + 119, "target gene in test split", 24)
rect(lx, y + 140, 22, 22, GREY, 0.4); text(lx + 34, y + 159, "panel only", 24)
text(lx, y + 222, "calibration set sizes n", 24, "bold")
for k, n in enumerate((25, 50, 100, 200, 400)):
    text(lx + k * 82, y + 258, str(n), 24, fill=GREEN)
mx = C2 + 1110
heat(mx, y + 60, 6, GREEN, lambda r, c: 0.35 + 0.55 * ((r * 5 + c * 7) % 4) / 3, s=11, gap=3, m=8)
text(mx, y + 175, "all genes", 24, fill=GREEN)

# ---------------------------------------------------------------- d responders
y = row_frame(Y, RH, 3, PURPLE, "d  Reproducible perturbations", ["Replicates A and B agree:", "correlation of at least 0.2", "Calibration sets of the same", "size drawn at random", "for comparison"])
prof = [0.9, -0.4, 0.6, 0.2, -0.8, 0.3, 0.7, -0.2]
noise = [-0.5, 0.6, -0.2, 0.7, 0.3, -0.6, 0.1, 0.5]
for k, (lab, b) in enumerate((("reproducible", prof), ("not reproducible", noise))):
    x0 = C2 + 20 + k * 270
    text(x0, y + 50, lab, 25, "bold", fill=PURPLE if k == 0 else GREY)
    bars(x0, y + 130, [v * (0.5 if k else 1) for v in prof] if k else prof, RED, w=14, gap=8, scale=45, op=0.9)
    text(x0 + 185, y + 136, "A", 24, fill=RED)
    bars(x0, y + 240, [v * 0.85 + 0.1 for v in b] if not k else b, INK, w=14, gap=8, scale=45, op=0.55)
    text(x0 + 185, y + 246, "B", 24)
    text(x0, y + 320, "agree" if k == 0 else "do not agree", 24, fill=PURPLE if k == 0 else GREY)
pm, pr = N.get("pilot_resp_method_median"), N.get("pilot_resp_random_median")
wx = C2 + 540
if pm is not None and pr is not None:
    for k, (lab, v, col) in enumerate((("largest response", pm, GREEN), ("random", pr, GREY))):
        x0 = wx + k * 250
        text(x0, y + 50, lab, 25, "bold", fill=col)
        for i in range(100):
            r, c = divmod(i, 10)
            if i < round(v):
                circle(x0 + 10 + c * 22, y + 80 + r * 22, 8, PURPLE, 0.9)
            else:
                circle(x0 + 10 + c * 22, y + 80 + r * 22, 7, "white", 1, GREY, 2)
    circle(wx + 515, y + 95, 8, PURPLE, 0.9); text(wx + 535, y + 103, "reproducible", 24, fill=PURPLE)
    circle(wx + 515, y + 133, 7, "white", 1, GREY, 2); text(wx + 535, y + 141, "not reproducible", 24)
else:
    circle(wx + 10, y + 120, 8, PURPLE, 0.9); text(wx + 30, y + 128, "reproducible", 24, fill=PURPLE)
    circle(wx + 10, y + 160, 7, "white", 1, GREY, 2); text(wx + 30, y + 168, "not reproducible", 24)

finish(Y, "FigurePilot")
