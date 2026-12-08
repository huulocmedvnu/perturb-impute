"""Predictor figure: the ridge predictor and the choice of its settings, as an SVG schematic exported to PNG (600 dpi) and PDF.
Rows: covariance, shrinkage intensity, ridge penalty, cross-validation inside the calibration set, prediction of the test set. Marks are schematic.
Canvas units: 10 per mm, 180 mm wide.
Usage: python3 predictor_figure.py SUMMARY_DIR OUT_DIR"""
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
RH = [310, 300, 320, 360, 300]
Y = frames(RH)
PAL = {"K562": BLUE, "RPE1": RED, "HepG2": GREEN, "Jurkat": PURPLE, "HCT116": ORANGE, "HEK293T": CYAN}
TEST = "HepG2"
REF = [a for a in PAL if a != TEST]

# ---------------------------------------------------------------- a second moments
y = row_frame(Y, RH, 0, INK, "a  Gene-gene covariance", ["Of each reference dataset,", "of their average and", "of the calibration set", "Same cell type as the test", "dataset excluded (here HepG2)"])
for k, a in enumerate(list(PAL) + ["average"]):
    x0 = C2 + k * 150
    out = a == TEST
    col = PAL.get(a, GREY)
    text(x0 + 55, y + 44, a, 24, "bold", "middle", fill=GREY if out else (col if a in PAL else INK))
    if out:
        rect(x0, y + 62, 110, 110, "none", 1, GREY, "8 6")
        line(x0 + 10, y + 72, x0 + 100, y + 162, GREY, 3); line(x0 + 100, y + 72, x0 + 10, y + 162, GREY, 3)
        text(x0 + 55, y + 210, "excluded", 23, anchor="middle", fill=GREY)
        continue
    rnd = random.Random(k)
    heat(x0 + 2, y + 64, 7, col, lambda r, c: 1.0 if r == c else 0.12 + 0.55 * rnd.random(), s=13, gap=2)
line(C2 + 1060, y + 60, C2 + 1060, y + 200, LINE, 3)
x0 = C2 + 1100
text(x0 + 55, y + 44, "calibration set", 24, "bold", "middle", fill=GREEN)
rnd = random.Random(40)
heat(x0 + 2, y + 64, 7, GREEN, lambda r, c: 1.0 if r == c else 0.12 + 0.55 * rnd.random(), s=13, gap=2)
text(C2, y + 260, "genes x genes, one matrix per source", 23)

# ---------------------------------------------------------------- b weight
y = row_frame(Y, RH, 1, BLUE, "b  Shrinkage intensity", ["Calibration covariance", "shrunk toward one reference", "covariance or the average", "0: calibration set only", "1: reference only"])
WS = (0, 0.1, 0.3, 0.5, 0.7, 0.9, 1)
rnd = random.Random(3)
P0 = [[1.0 if r == c else 0.1 + 0.6 * rnd.random() for c in range(6)] for r in range(6)]
R0 = [[1.0 if r == c else 0.1 + 0.6 * rnd.random() for c in range(6)] for r in range(6)]
heat(C2 + 10, y + 70, 6, GREEN, lambda r, c: P0[r][c], s=14, gap=2)
text(C2 + 57, y + 200, "calibration", 24, anchor="middle", fill=GREEN)
for k, w in enumerate(WS):
    x0 = C2 + 160 + k * 120
    heat(x0, y + 82, 6, mix(GREEN, BLUE, w), lambda r, c: (1 - w) * P0[r][c] + w * R0[r][c], s=11, gap=2)
    text(x0 + 38, y + 200, "0" if w == 0 else ("1" if w == 1 else f"{w:.1f}"), 24, anchor="middle")
line(C2 + 160, y + 62, C2 + 160 + 6 * 120 + 76, y + 62, GREY, 3, head=True)
text(C2 + 160, y + 50, "shrinkage intensity", 24, "bold")
xr = C2 + 160 + 7 * 120 + 20
heat(xr, y + 70, 6, BLUE, lambda r, c: R0[r][c], s=14, gap=2)
text(xr + 47, y + 200, "reference", 24, anchor="middle", fill=BLUE)
text(C2 + 160, y + 250, "shrunk covariance at each intensity", 23)

# ---------------------------------------------------------------- c ridge penalty
y = row_frame(Y, RH, 2, PURPLE, "c  Ridge regression", ["Other genes predicted from", "the panel genes, using the", "shrunk covariance", "A larger penalty shrinks", "the coefficients"])
ox, oy = C2 + 30, y + 80
for i in range(5):
    circle(ox, oy + i * 34, 11, RED)
for j in range(8):
    circle(ox + 240, oy - 15 + j * 24, 9, ORANGE)
for i in range(5):
    for j in range(8):
        line(ox + 12, oy + i * 34, ox + 230, oy - 15 + j * 24, PURPLE, 1.2)
text(ox - 10, oy + 200, "panel genes", 24, fill=RED)
text(ox + 250, oy + 200, "other genes", 24, anchor="middle", fill=ORANGE)
coef = [0.9, -0.6, 0.4, -0.3, 0.7, 0.2, -0.5]
text(C2 + 470, y + 50, "coefficients at each penalty", 24, "bold")
for k, pen in enumerate((0.1, 0.3, 1, 3)):
    x0 = C2 + 470 + k * 190
    sh = 1 / (1 + 0.8 * pen)
    bars(x0, y + 160, [v * sh for v in coef], PURPLE, w=14, gap=7, scale=75, op=0.85)
    text(x0 + 70, y + 270, f"penalty {pen}", 24, anchor="middle")

# ---------------------------------------------------------------- d cross-validation
y = row_frame(Y, RH, 3, GREEN, "d  Cross-validation", ["5 folds in the calibration set", "Perturbations of the same", "target gene in one fold", "Every setting scored on", "the held-out folds", "Best setting chosen"])
TG = [PINK, CYAN, ORANGE, BLUE, PURPLE, RED, GREEN, GREY, "#FECB52", "#B6E880"]
folds = [[0, 0, 5], [1, 6, 6], [2, 2, 2], [3, 7], [4, 8, 9]]
fx = C2 + 10
text(fx, y + 44, "calibration set", 24, "bold")
for f, col_ in enumerate(folds):
    x0 = fx + f * 62
    text(x0 + 16, y + 82, str(f + 1), 24, anchor="middle")
    for i, t in enumerate(col_):
        rect(x0, y + 96 + i * 38, 32, 32, TG[t], 0.9)
    rect(x0 - 6, y + 90, 44, 3 * 38 + 6, "none", 1, LINE, sw=2)
text(fx, y + 260, "colour: target gene", 23)
text(fx, y + 290, "column: fold", 23)
rx = C2 + 330
text(rx, y + 44, "five rounds", 24, "bold")
for r in range(5):
    for f in range(5):
        rect(rx + f * 32, y + 66 + r * 32, 28, 26, GREEN if f != r else PURPLE, 0.35 if f != r else 0.9)
rect(rx, y + 244, 22, 22, GREEN, 0.35); text(rx + 32, y + 263, "fit", 24)
rect(rx, y + 282, 22, 22, PURPLE, 0.9); text(rx + 32, y + 301, "held out", 24, fill=PURPLE)
arrow(C2 + 505, y + 140, C2 + 550)
# settings: weight x penalty, one layer per reference
gx, gy = C2 + 640, y + 110
Q = 42
WL = ["0", "0.1", "0.3", "0.5", "0.7", "0.9", "1"]
PL = ["0.1", "0.3", "1", "3"]
rnd = random.Random(8)
for L in range(5, -1, -1):
    ox_, oy_ = gx + L * 12, gy - L * 12
    if L:
        rect(ox_ - 3, oy_ - 3, 7 * Q + 3, 4 * Q + 3, "white", 1, LINE, sw=2)
        continue
    for i in range(4):
        for j in range(7):
            v = 0.15 + 0.6 * rnd.random()
            if (i, j) == (2, 4):
                v = 0.95
            rect(ox_ + j * Q, oy_ + i * Q, Q - 3, Q - 3, PURPLE, v)
rect(gx + 4 * Q - 3, gy + 2 * Q - 3, Q + 3, Q + 3, "none", 1, INK, sw=4)
for j, w in enumerate(WL):
    if j % 3:
        continue
    text(gx + j * Q + (Q - 3) / 2, gy + 4 * Q + 28, w, 23, anchor="middle")
text(gx + 3.5 * Q, gy + 4 * Q + 60, "shrinkage intensity", 24, "bold", "middle")
for i, p in enumerate(PL):
    text(gx - 12, gy + i * Q + Q / 2 + 7, p, 23, anchor="end")
add(f"<text transform='translate({gx - 62},{gy + 2 * Q}) rotate(-90)' font-family='{FONT}' font-size='24' font-weight='bold' text-anchor='middle' fill='{INK}'>penalty</text>")
text(gx + 7 * Q + 70, gy - 70, "reference dataset", 24, "bold")
text(gx + 7 * Q + 70, gy - 40, "or average: one", 24)
text(gx + 7 * Q + 70, gy - 10, "layer each", 24)
line(gx + 7 * Q + 64, gy - 78, gx + 7 * Q + 52, gy - 58, GREY, 2.5)
text(gx + 7 * Q + 70, gy + 92, "chosen setting", 24, "bold")
line(gx + 7 * Q + 62, gy + 84, gx + 5 * Q + 4, gy + 2 * Q + 18, INK, 2.5)
text(gx + 7 * Q + 70, gy + 150, "darker: better on", 24)
text(gx + 7 * Q + 70, gy + 180, "held-out folds", 24)

# ---------------------------------------------------------------- e predict
y = row_frame(Y, RH, 4, ORANGE, "e  Predict the test set", ["Chosen setting fitted on", "the whole calibration set", "Panel profile of every test", "perturbation in, all other", "genes out"])
PAN = (1, 4, 7, 10, 13)
mx, my = C2 + 10, y + 60
heat(mx, my, 9, RED, lambda r, c: 0.35 + 0.5 * ((r * 7 + c * 3) % 5) / 4 if c in PAN else None, s=13, gap=3, m=16)
text(mx, my + 180, "panel genes measured", 23, fill=RED)
arrow(C2 + 290, y + 130, C2 + 350)
rect(C2 + 370, y + 95, 170, 70, PURPLE, 0.15, PURPLE)
text(C2 + 455, y + 139, "predictor", 25, "bold", "middle", fill=PURPLE)
arrow(C2 + 560, y + 130, C2 + 620)
mx = C2 + 640
heat(mx, my, 9, ORANGE, lambda r, c: 0.25 + 0.55 * ((r * 5 + c * 11) % 7) / 6, s=13, gap=3, m=16)
for c in PAN:
    for r in range(9):
        rect(mx + c * 16, my + r * 16, 13, 13, RED, 0.35 + 0.5 * ((r * 7 + c * 3) % 5) / 4)
text(mx, my + 180, "other genes predicted", 23, fill=ORANGE)
text(C2 + 940, y + 110, "every test", 24)
text(C2 + 940, y + 140, "perturbation,", 24)
text(C2 + 940, y + 170, "all genes", 24)

finish(Y, "FigurePredictor")
