"""Profiles figure: how the z-score profiles of every dataset are built, as an SVG schematic exported to PNG (600 dpi) and PDF.
Rows: cells to halves, pseudobulk z-scores, reference and test datasets, patient cohorts. Marks are schematic,
cohort counts in d from numbers.json when present.
Canvas units: 10 per mm, 180 mm wide.
Usage: python3 profiles_figure.py SUMMARY_DIR OUT_DIR"""
import json, os, random, subprocess, sys

_nf = os.path.join(sys.argv[1], "numbers.json")
N = json.load(open(_nf)) if os.path.exists(_nf) else {}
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


def person(cx, y, col, s=1.0):
    """patient or donor icon: head and shoulders, top at y"""
    circle(cx, y + 14 * s, 13 * s, col, 0.9)
    add(f"<path d='M{cx - 24 * s:.1f},{y + 62 * s:.1f} Q{cx - 24 * s:.1f},{y + 32 * s:.1f} {cx:.1f},{y + 32 * s:.1f} "
        f"Q{cx + 24 * s:.1f},{y + 32 * s:.1f} {cx + 24 * s:.1f},{y + 62 * s:.1f} Z' fill='{col}' fill-opacity='0.9'/>")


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
RH = [330, 375, 385, 450]
Y = frames(RH)

# ---------------------------------------------------------------- a halves
y = row_frame(Y, RH, 0, RED, "a  Split-half replicates", ["Perturbations with at least", "50 cells, each cell above", "500 UMIs", "Cells ordered by channel", "where given, then assigned", "alternately to split-half", "replicates A and B", "CD4 T cells: donors 1 and 2", "against donors 3 and 4"])
rnd = random.Random(5)
pts = [(rnd.uniform(-1, 1), rnd.uniform(-1, 1)) for _ in range(80)]
pts = [p for p in pts if p[0] ** 2 + p[1] ** 2 < 1][:12]
CH = (CYAN, ORANGE)
cx, cy = C2 + 100, y + 150
for i, (a, b) in enumerate(pts):
    circle(cx + a * 75, cy + b * 70, 11, CH[i % 2], 0.85)
text(cx, y + 50, "cells of one", 23, anchor="middle")
text(cx, y + 76, "perturbation", 23, anchor="middle")
for k, lab in enumerate(("channel 1", "channel 2")):
    circle(C2 + 20, y + 262 + k * 32, 9, CH[k], 0.85)
    text(C2 + 38, y + 270 + k * 32, lab, 23)
arrow(C2 + 200, cy, C2 + 270)
text(C2 + 235, cy - 18, "order", 23, anchor="middle")
# ordered row: channel 1 cells first, then channel 2, alternate fill A and B
sx = C2 + 300
for i in range(12):
    ch = 0 if i < 6 else 1
    x = sx + i * 30
    circle(x, cy, 11, CH[ch], 0.85)
    text(x, cy + 44, "A" if i % 2 == 0 else "B", 22, "bold", "middle", fill=RED if i % 2 == 0 else INK)
line(sx - 12, cy - 26, sx + 5 * 30 + 12, cy - 26, CYAN, 3)
line(sx + 6 * 30 - 12, cy - 26, sx + 11 * 30 + 12, cy - 26, ORANGE, 3)
text(sx + 165, cy - 42, "ordered cells", 23, anchor="middle")
arrow(C2 + 650, cy - 10, C2 + 720)
text(C2 + 685, cy - 28, "split", 23, anchor="middle")
for k, (col, op, lab) in enumerate(((RED, 0.85, "replicate A"), (INK, 0.55, "replicate B"))):
    yy = cy - 50 + k * 100
    for i in range(6):
        circle(C2 + 750 + i * 22, yy, 9, col, op)
    text(C2 + 750 - 10, yy - 20, lab, 23, "bold", fill=col)
# CD4 T cells: halves by donor
line(C2 + 900, y + 40, C2 + 900, y + 290, LINE, 3)
dx = C2 + 940
text(dx, y + 50, "CD4 T cells", 24, "bold")
for d in range(4):
    col = RED if d < 2 else INK
    person(dx + 30 + d * 75 + (20 if d > 1 else 0), y + 80, col, 0.95)
    text(dx + 30 + d * 75 + (20 if d > 1 else 0), y + 172, str(d + 1), 22, anchor="middle")
text(dx + 290 / 2, y + 260, "donors", 22, anchor="middle")
for k, (col, lab) in enumerate(((RED, "replicate A"), (INK, "replicate B"))):
    x1 = dx + 5 + k * 170; x2 = x1 + 125
    line(x1, y + 192, x2, y + 192, col, 3)
    line(x1, y + 184, x1, y + 192, col, 3); line(x2, y + 184, x2, y + 192, col, 3)
    text((x1 + x2) / 2, y + 225, lab, 23, "bold", "middle", fill=col)

# ---------------------------------------------------------------- b pseudobulk z-scores
y = row_frame(Y, RH, 1, BLUE, "b  Pseudobulk z-scores", ["Counts of each cell scaled to", "10,000 UMIs, averaged per", "replicate and over control cells", "Difference divided by its", "standard error, SD pooled over", "control cells and all replicates", "Genes: the 7,094 of the", "K562 reference dataset", "Drugs: each dose a perturbation"])
ya = y + 150          # lane of half A
yc = y + 305          # lane of control cells
cells = [[3, 1, 4, 2, 1], [6, 2, 7, 5, 2], [2, 1, 2, 1, 1]]
text(C2 + 20, y + 50, "cells of replicate A, counts", 23, fill=RED)
for k, c in enumerate(cells):
    circle(C2 + 30, ya - 45 + k * 40, 9, RED, 0.85)
    bars(C2 + 52, ya - 38 + k * 40, [v / 7 for v in c], GREY, w=9, gap=4, scale=28, op=0.8)
arrow(C2 + 140, ya, C2 + 220)
text(C2 + 180, ya - 18, "scale", 23, anchor="middle")
text(C2 + 180, ya + 30, "to 10,000", 20, anchor="middle", fill=GREY)
text(C2 + 180, ya + 52, "UMIs", 20, anchor="middle", fill=GREY)
for k, c in enumerate(cells):
    s = sum(c)
    bars(C2 + 240, ya - 38 + k * 40, [2.2 * v / s for v in c], BLUE, w=9, gap=4, scale=28, op=0.8)
arrow(C2 + 320, ya, C2 + 400)
text(C2 + 360, ya - 18, "average", 23, anchor="middle")
mA = [0.95, 0.25, 0.9, 0.55, 0.3]
mC = [0.55, 0.35, 0.45, 0.6, 0.15]
bars(C2 + 420, ya + 20, mA, RED, w=14, gap=6, scale=60, op=0.9)
text(C2 + 465, ya + 50, "mean, replicate A", 22, anchor="middle", fill=RED)
# control lane
rnd = random.Random(8)
for i in range(10):
    circle(C2 + 30 + (i % 5) * 22, yc - 40 + (i // 5) * 24 + rnd.uniform(-3, 3), 9, GREY, 0.6)
text(C2 + 20, yc + 22, "control cells", 23)
arrow(C2 + 160, yc - 28, C2 + 400)
text(C2 + 280, yc - 46, "scale, average", 23, anchor="middle")
bars(C2 + 420, yc - 8, mC, GREY, w=14, gap=6, scale=60, op=0.9)
text(C2 + 465, yc + 22, "control mean", 22, anchor="middle")
# subtract
xd = C2 + 660
line(C2 + 530, ya - 10, xd - 20, y + 222, GREY, 4, head=True)
line(C2 + 530, yc - 30, xd - 20, y + 238, GREY, 4, head=True)
text(C2 + 545, y + 238, "subtract", 23)
dif = [a - c for a, c in zip(mA, mC)]
yd = y + 230
bars(xd, yd, dif, BLUE, w=14, gap=6, scale=110, op=0.9)
text(xd + 45, yd + 80, "difference", 22, anchor="middle", fill=BLUE)
arrow(xd + 120, yd, xd + 250)
text(xd + 185, yd - 40, "divide by", 23, anchor="middle")
text(xd + 185, yd - 14, "standard error", 23, anchor="middle")
se = [0.12, 0.08, 0.15, 0.1, 0.07]
bars(xd + 150, yd + 60, se, GREY, w=8, gap=5, scale=110, op=0.8)
z = [d / s * 0.16 for d, s in zip(dif, se)]
xz = xd + 275
bars(xz, yd, z, RED, w=14, gap=6, scale=110, op=0.9)
text(xz + 125, yd - 30, "replicate A", 23, "bold", fill=RED)
text(xz + 125, yd, "z-scores per gene", 23)
text(xz + 125, yd + 30, "and perturbation", 23)
text(xz + 125, yd + 60, "replicate B alike", 23)

# ---------------------------------------------------------------- c datasets
y = row_frame(Y, RH, 2, GREEN, "c  Reference datasets", ["K562, RPE1, HepG2, Jurkat,", "HCT116, HEK293T: z-scores", "of replicates A and B combined", "Five other than K562 on the", "6,414 common genes", "Same cell type as the test", "dataset excluded", "Test datasets: at most 2,500", "perturbations, drawn at random"])
PAL = {"K562": BLUE, "RPE1": RED, "HepG2": GREEN, "Jurkat": PURPLE, "HCT116": ORANGE, "HEK293T": CYAN}
TEST = "HepG2"
hy = y + 115
xs = {"K562": C2 + 20}
for k, a in enumerate(list(PAL)[1:]):
    xs[a] = C2 + 190 + k * 118
for a, x0 in xs.items():
    m = 8 if a == "K562" else 6
    wd = m * 13 - 2
    col = PAL[a]
    out = a == TEST
    text(x0 + wd / 2, hy + 120, a, 24, "bold", "middle", fill=GREY if out else col)
    if out:
        rect(x0 - 2, hy - 2, wd + 4, 7 * 13 + 2, "none", 1, GREY, "8 6")
        line(x0 + 6, hy + 6, x0 + wd - 6, hy + 7 * 13 - 8, GREY, 3); line(x0 + wd - 6, hy + 6, x0 + 6, hy + 7 * 13 - 8, GREY, 3)
        text(x0 + wd / 2, hy + 150, "excluded", 23, anchor="middle", fill=GREY)
        continue
    r_ = random.Random(len(a) * 7 + m)
    heat(x0, hy, 7, col, lambda r, c: 0.12 + 0.8 * r_.random() ** 2, s=11, gap=2, m=m)
text(xs["K562"] + 51, hy - 20, "7,094 genes", 22, anchor="middle")
x1, x2 = xs["RPE1"], xs["HEK293T"] + 76
line(x1, hy - 14, x2, hy - 14, INK, 2.5)
line(x1, hy - 14, x1, hy - 6, INK, 2.5); line(x2, hy - 14, x2, hy - 6, INK, 2.5)
text((x1 + x2) / 2, hy - 26, "6,414 common genes", 22, anchor="middle")
text(xs["K562"], y + 50, "reference datasets, perturbations by genes", 23)
text(xs["K562"], hy + 205, "z-scores, replicates combined", 22, fill=GREY)
# test dataset
line(C2 + 840, y + 40, C2 + 840, y + 350, LINE, 3)
tx = C2 + 880
text(tx, y + 50, "test dataset, here HepG2", 23, "bold", fill=GREEN)
r_ = random.Random(31)
vals = [[r_.random() ** 2 for _ in range(8)] for _ in range(9)]
heat(tx + 24, hy - 12, 9, INK, lambda r, c: 0.1 + 0.45 * vals[r][c], s=11, gap=2, m=8)
heat(tx, hy - 30, 9, RED, lambda r, c: 0.12 + 0.75 * vals[r][c], s=11, gap=2, m=8)
text(tx + 145, hy + 2, "replicate A", 23, "bold", fill=RED)
text(tx + 145, hy + 30, "replicate B", 23, "bold")
text(tx, hy + 150, "at most 2,500 perturbations,", 22)
text(tx, hy + 177, "drawn at random", 22)
text(tx, hy + 205, "genes of the K562 reference", 22, fill=GREY)

# ---------------------------------------------------------------- d patient cohorts
pa = [N.get("luoma_patients"), N.get("luoma_profiles"), N.get("feline_patients"), N.get("feline_profiles")]
y = row_frame(Y, RH, 3, PURPLE, "d  Patient cohorts", ["Groups: patient, time point", "and, in the Luoma cohort,", "cell type", "Split-half replicates by", "alternate cells, at least 20", "cells per replicate", "Log of counts per 10,000", "plus 0.01, per replicate", "Genes with pre-treatment mean", "at least 0.05 counts per 10,000", "Each gene scaled by its noise", "SD from the replicate differences"])
CT = (("T", BLUE), ("NK", GREEN), ("B", ORANGE), ("myeloid", PINK))
person(C2 + 45, y + 75, PURPLE, 1.1)
text(C2 + 45, y + 170, "patient", 23, anchor="middle", fill=PURPLE)
ty = y + 105
tl0, tl1 = C2 + 120, C2 + 520
line(tl0, ty, tl1, ty, INK, 2.5, head=False)
TP = ((C2 + 160, "pre-", "treatment"), (C2 + 300, "later", "time point"), (C2 + 440, "later", "time point"))
for k, (x, l1, l2) in enumerate(TP):
    line(x, ty - 10, x, ty + 10, INK, 3)
    text(x, ty - 44, l1, 22, anchor="middle", fill=PURPLE if k == 0 else INK)
    text(x, ty - 20, l2, 22, anchor="middle", fill=PURPLE if k == 0 else INK)
    r_ = random.Random(k + 3)
    for i in range(12):
        circle(x - 33 + (i % 4) * 22, ty + 42 + (i // 4) * 22 + r_.uniform(-3, 3), 8, CT[(i + k) % 4][1], 0.85)
text(tl0, ty + 140, "cell types", 22)
for k, (lab, col) in enumerate(CT):
    xx = tl0 + 110 + [0, 60, 135, 190][k]
    circle(xx, ty + 133, 8, col, 0.85)
    text(xx + 14, ty + 141, lab, 22)
# one group: response, half by half, then scaled
line(C2 + 560, y + 40, C2 + 560, y + 420, LINE, 3)
gx = C2 + 600
text(gx, y + 50, "one group, log expression per replicate", 23)
LT = [0.9, 0.45, 0.8, 0.35, 0.6]
PR = [0.5, 0.55, 0.35, 0.4, 0.55]
RS = [a - b for a, b in zip(LT, PR)]
for k, (col, op, lab, jit) in enumerate(((RED, 0.9, "replicate A", 0.0), (INK, 0.55, "replicate B", 0.06))):
    yl = y + 165 + k * 180
    text(gx, yl - 82, lab, 23, "bold", fill=col)
    lt = [v + jit * (1 if i % 2 else -1) for i, v in enumerate(LT)]
    pr = [v - jit * (1 if i % 2 else -1) * 0.5 for i, v in enumerate(PR)]
    bars(gx, yl, lt, col, w=11, gap=5, scale=60, op=op)
    text(gx + 37, yl + 26, "later", 21, anchor="middle")
    bars(gx + 105, yl, pr, PURPLE, w=11, gap=5, scale=60, op=0.75 if k == 0 else 0.45)
    text(gx + 142, yl + 26, "pre-treatment", 21, anchor="middle", fill=PURPLE)
    arrow(gx + 205, yl - 20, gx + 290)
    text(gx + 248, yl - 38, "subtract", 22, anchor="middle")
    rs = [a - b for a, b in zip(lt, pr)]
    bars(gx + 310, yl - 20, rs, col, w=11, gap=5, scale=80, op=op)
    text(gx + 347, yl + 26, "response", 21, anchor="middle", fill=col)
    arrow(gx + 410, yl - 20, gx + 500)
    text(gx + 455, yl - 38, "scale", 22, anchor="middle")
    bars(gx + 520, yl - 20, [v * 1.6 for v in rs], col, w=11, gap=5, scale=80, op=op)
    text(gx + 557, yl + 26, "profile", 21, anchor="middle", fill=col)
# noise SD per gene from the half differences, feeding both scale arrows
nx = gx + 425
bars(nx, y + 238, [0.25, 0.15, 0.3, 0.2, 0.12], GREY, w=8, gap=4, scale=80, op=0.85)
text(nx + 28, y + 266, "noise SD per gene", 21, anchor="middle", fill=GREY)

finish(Y, "FigureProfiles")
