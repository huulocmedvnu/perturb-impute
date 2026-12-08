"""Comparators figure: the comparator methods, as an SVG schematic exported to PNG (600 dpi) and PDF.
Rows: reference covariance without a calibration set, k-nearest-neighbour regression, orthogonal matching pursuit,
matrix completion, kernel ridge regression of residuals.
Marks are schematic. numbers.json in SUMMARY_DIR is read when present and is not required.
Canvas units: 10 per mm, 180 mm wide.
Usage: python3 comparators_figure.py SUMMARY_DIR OUT_DIR"""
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


def matrix(x, y, kinds, npan, nall, s=12, gap=3, seed=0):
    """rows of a profile matrix: kinds per row = (colour of the panel part, colour of the other part or None, opacity of the other part)"""
    rnd = random.Random(seed)
    for r, (cp, co, oo) in enumerate(kinds):
        for c in range(nall):
            v = 0.3 + 0.6 * rnd.random()
            if c < npan:
                rect(x + c * (s + gap), y + r * (s + gap), s, s, cp, v)
            elif co is None:
                rect(x + c * (s + gap), y + r * (s + gap), s, s, EMPTY, 1)
            else:
                rect(x + c * (s + gap), y + r * (s + gap), s, s, co, v * oo)


start()
RH = [300, 330, 360, 380, 360]
Y = frames(RH)
PANEL = [0.9, -0.4, 0.6, 0.2, -0.8, 0.3, 0.7, -0.5]
OTHER = [0.5, -0.7, 0.3, 0.8, -0.2, -0.6, 0.4, 0.7, -0.3, 0.2]

# ---------------------------------------------------------------- a average reference
y = row_frame(Y, RH, 0, BLUE, "a  Reference covariance,\nno calibration set", ["Panel of the proposed method", "Covariance of the reference", "datasets of other cell types,", "averaged", "Ridge predictor, penalty 0.1"])
PAN = (1, 4, 7, 10)
kx, ky = C2 + 10, y + 70
heat(kx, ky, 7, BLUE, lambda r, c: 0.3 + 0.55 * ((r * 5 + c * 7) % 6) / 5, s=12, gap=3, m=12)
for c in PAN:
    rect(kx + c * 15 - 2, ky - 2, 16, 7 * 15 + 1, "none", 1, RED, sw=2.5)
text(kx, y + 50, "reference datasets, averaged", 24, "bold", fill=BLUE)
text(kx, y + 212, "panel of the", 23, fill=RED)
text(kx, y + 240, "proposed method", 23, fill=RED)
arrow(C2 + 210, y + 122, C2 + 270)
rnd = random.Random(4)
heat(C2 + 290, y + 70, 7, BLUE, lambda r, c: 1.0 if r == c else 0.12 + 0.55 * rnd.random(), s=13, gap=2)
text(C2 + 290, y + 212, "reference", 23, fill=BLUE)
text(C2 + 290, y + 240, "covariance", 23, fill=BLUE)
arrow(C2 + 420, y + 122, C2 + 480)
rect(C2 + 500, y + 82, 180, 80, PURPLE, 0.15, PURPLE)
text(C2 + 590, y + 116, "ridge", 25, "bold", "middle", fill=PURPLE)
text(C2 + 590, y + 146, "penalty 0.1", 23, anchor="middle", fill=PURPLE)
arrow(C2 + 700, y + 122, C2 + 760)
mx = C2 + 780
heat(mx, y + 70, 7, ORANGE, lambda r, c: 0.25 + 0.55 * ((r * 5 + c * 11) % 7) / 6, s=12, gap=3, m=12)
for c in PAN:
    for r in range(7):
        rect(mx + c * 15, y + 70 + r * 15, 12, 12, RED, 0.35 + 0.5 * ((r * 7 + c * 3) % 5) / 4)
text(mx, y + 50, "test dataset", 24, "bold")
text(mx, y + 212, "panel genes in", 23, fill=RED)
text(mx, y + 240, "other genes out", 23, fill=ORANGE)
text(C2 + 1000, y + 116, "no calibration set", 24, "bold", fill=GREY)
text(C2 + 1000, y + 146, "from the", 23, fill=GREY)
text(C2 + 1000, y + 174, "test dataset", 23, fill=GREY)

# ---------------------------------------------------------------- b nearest reference perturbations
y = row_frame(Y, RH, 1, CYAN, "b  k-nearest-neighbour\nregression", ["Test panel profile correlated", "with every reference perturbation", "of other cell types, pooled", "Other genes of the 20 most", "correlated perturbations", "averaged, weighted by correlation"])
text(C2 + 10, y + 50, "test perturbation", 24, "bold", fill=RED)
bars(C2 + 10, y + 160, PANEL, RED, w=12, gap=5, scale=55, op=0.9)
text(C2 + 10, y + 250, "panel profile", 23, fill=RED)
arrow(C2 + 170, y + 160, C2 + 240)
text(C2 + 205, y + 140, "correlate", 23, anchor="middle")
DS = [BLUE, GREEN, PURPLE, ORANGE, BLUE, PURPLE]
CORR = [0.92, 0.85, 0.78, 0.41, 0.22, 0.08]
rx = C2 + 290
text(C2 + 262, y + 50, "pooled reference perturbations", 24, "bold")
rnd = random.Random(21)
for i, (dc, cr) in enumerate(zip(DS, CORR)):
    yy = y + 90 + i * 34
    rect(rx - 28, yy - 9, 16, 16, dc, 0.9)
    prof = [v * cr + (1 - cr) * rnd.uniform(-0.8, 0.8) for v in PANEL]
    bars(rx, yy, prof, GREY, w=8, gap=3, scale=14, op=0.8)
    rect(rx + 110, yy - 8, 120 * cr, 16, CYAN, 0.9 if i < 3 else 0.35)
text(rx + 110, y + 290, "correlation", 23, fill=CYAN)
text(rx - 28, y + 318, "colour: reference dataset", 23)
bx = rx + 245
line(bx, y + 80, bx, y + 168, CYAN, 3)
line(bx - 8, y + 80, bx, y + 80, CYAN, 3); line(bx - 8, y + 168, bx, y + 168, CYAN, 3)
text(bx + 12, y + 118, "20 most", 23, "bold", fill=CYAN)
text(bx + 12, y + 146, "correlated", 23, "bold", fill=CYAN)
ox = C2 + 690
text(ox, y + 50, "their other genes", 24, "bold", fill=ORANGE)
for i in range(3):
    yy = y + 90 + i * 34
    prof = [v * CORR[i] + 0.25 * rnd.uniform(-1, 1) for v in OTHER]
    bars(ox, yy, prof, ORANGE, w=8, gap=3, scale=14, op=0.3 + 0.7 * CORR[i])
text(ox, y + 212, "darker: higher", 23)
text(ox, y + 240, "correlation", 23)
arrow(C2 + 830, y + 140, C2 + 900)
text(C2 + 865, y + 120, "average", 23, anchor="middle")
text(C2 + 920, y + 50, "test perturbation", 24, "bold")
bars(C2 + 920, y + 160, OTHER, ORANGE, w=14, gap=6, scale=55, op=0.9)
text(C2 + 920, y + 250, "other genes predicted", 23, fill=ORANGE)

# ---------------------------------------------------------------- c sparse reference combination
y = row_frame(Y, RH, 2, PURPLE, "c  Orthogonal matching\npursuit", ["Picks 10 reference", "perturbations whose centred,", "unit-norm panel profiles best", "combine into the test", "panel profile", "Same coefficients applied", "to their other genes"])
text(C2 + 10, y + 50, "test perturbation", 24, "bold", fill=RED)
bars(C2 + 10, y + 165, PANEL, RED, w=12, gap=5, scale=55, op=0.9)
text(C2 + 10, y + 255, "centred panel", 23, fill=RED)
text(C2 + 10, y + 283, "profile", 23, fill=RED)
arrow(C2 + 170, y + 165, C2 + 240)
text(C2 + 205, y + 145, "fit", 23, anchor="middle")
text(C2 + 262, y + 50, "10 picked reference perturbations", 24, "bold")
COEF = [0.8, -0.5, 0.3]
zx = C2 + 300
rnd = random.Random(31)
for i, cf in enumerate(COEF):
    yy = y + 100 + i * 50
    rect(zx if cf > 0 else zx + 60 * cf, yy - 9, abs(60 * cf), 18, PURPLE, 0.9)
    prof = [rnd.uniform(-1, 1) for _ in PANEL]
    bars(C2 + 380, yy, prof, GREY, w=8, gap=3, scale=18, op=0.8)
    bars(C2 + 500, yy, [rnd.uniform(-1, 1) for _ in OTHER], ORANGE, w=8, gap=3, scale=18, op=0.85)
line(zx, y + 80, zx, y + 220, INK, 2)
text(zx, y + 255, "coefficient", 23, anchor="middle", fill=PURPLE)
text(C2 + 380, y + 255, "panel,", 23)
text(C2 + 380, y + 283, "unit norm", 23)
text(C2 + 500, y + 255, "other genes", 23, fill=ORANGE)
arrow(C2 + 640, y + 165, C2 + 710)
text(C2 + 675, y + 145, "apply", 23, anchor="middle")
text(C2 + 730, y + 50, "test perturbation", 24, "bold")
bars(C2 + 730, y + 165, OTHER[::-1], ORANGE, w=14, gap=6, scale=55, op=0.9)
text(C2 + 730, y + 255, "other genes predicted", 23, fill=ORANGE)

# ---------------------------------------------------------------- d matrix completion
y = row_frame(Y, RH, 3, ORANGE, "d  Matrix completion", ["Calibration rows complete,", "test rows panel genes only", "Soft-thresholded low-rank", "fill, rank at most 100", "Penalty set by hiding the", "other genes of one fifth of", "the calibration rows", "Second version: 150 rows of", "each reference dataset added"])
NPAN, NALL, S, G = 4, 14, 12, 3
P = (GREEN, GREEN, 1.0)
H = (GREEN, None, 1.0)
T = (RED, None, 1.0)
kinds = [P, P, H, P, P, T, T, T, T]
my = y + 80


def heads(x):
    line(x, my - 14, x + NPAN * (S + G) - G, my - 14, RED, 5)
    line(x + NPAN * (S + G), my - 14, x + NALL * (S + G) - G, my - 14, ORANGE, 5)


def hidden_box(x, r):
    rect(x + NPAN * (S + G) - 2, my + r * (S + G) - 2, (NALL - NPAN) * (S + G) - G + 4, S + 4, "none", 1, INK, "5 4", 2)


ax = C2 + 10
heads(ax)
text(ax, my - 26, "panel", 23, fill=RED)
text(ax + NPAN * (S + G) + 12, my - 26, "other genes", 23, fill=ORANGE)
matrix(ax, my, kinds, NPAN, NALL, seed=1)
hidden_box(ax, 2)
text(ax + NALL * (S + G) + 10, my + 2 * (S + G) + 11, "calibration", 23, fill=GREEN)
text(ax + NALL * (S + G) + 10, my + 6 * (S + G) + 18, "test", 23, fill=RED)
arrow(C2 + 370, my + 65, C2 + 420)
text(C2 + 395, my + 45, "fill", 23, anchor="middle")
fx = C2 + 440
heads(fx)
matrix(fx, my, [P, P, (GREEN, ORANGE, 0.75), P, P, (RED, ORANGE, 0.75), (RED, ORANGE, 0.75), (RED, ORANGE, 0.75), (RED, ORANGE, 0.75)], NPAN, NALL, seed=1)
hidden_box(fx, 2)
text(fx, my + 9 * (S + G) + 26, "low rank, at most 100", 23)
rect(ax, y + 300, 30, 16, "none", 1, INK, "5 4", 2)
text(ax + 42, y + 315, "hidden to choose the penalty", 23)
line(C2 + 700, y + 40, C2 + 700, y + 340, LINE, 3)
sx = C2 + 730
text(sx, y + 44, "second version", 24, "bold")
RC = [BLUE, BLUE, PURPLE, PURPLE, CYAN, CYAN]
kinds2 = [P, P, H, P] + [(c, c, 1.0) for c in RC] + [T, T, T]
my2 = y + 80
heads(sx)
matrix(sx, my2, kinds2, NPAN, NALL, seed=2)
rect(sx + NPAN * (S + G) - 2, my2 + 2 * (S + G) - 2, (NALL - NPAN) * (S + G) - G + 4, S + 4, "none", 1, INK, "5 4", 2)
lx = sx + NALL * (S + G) + 10
text(lx, my2 + 1 * (S + G) + 18, "calibration", 23, fill=GREEN)
text(lx, my2 + 5 * (S + G) + 14, "150 of each", 23)
text(lx, my2 + 7 * (S + G) + 14, "reference", 23)
text(lx, my2 + 9 * (S + G) + 14, "dataset", 23)
text(lx, my2 + 11 * (S + G) + 18, "test", 23, fill=RED)

# ---------------------------------------------------------------- e kernel correction
y = row_frame(Y, RH, 4, PINK, "e  Kernel ridge regression\nof residuals", ["Calibration set: out-of-fold", "ridge residual on other genes", "Gaussian kernel ridge from", "the panel profile to it", "Penalty, none included,", "by 5-fold cross-validation", "Added to the ridge prediction"])
MEAS = [0.8, -0.6, 0.5, 0.7, -0.3, -0.7, 0.4, 0.6]
RIDGE = [0.6, -0.4, 0.6, 0.3, -0.2, -0.3, 0.5, 0.2]
text(C2 + 10, y + 40, "calibration set,", 23, fill=GREEN)
text(C2 + 10, y + 68, "measured", 23, fill=GREEN)
bars(C2 + 10, y + 115, MEAS, GREEN, w=12, gap=5, scale=40, op=0.9)
bars(C2 + 10, y + 225, RIDGE, PURPLE, w=12, gap=5, scale=40, op=0.9)
text(C2 + 10, y + 295, "ridge, out of fold", 23, fill=PURPLE)
arrow(C2 + 160, y + 170, C2 + 230)
text(C2 + 195, y + 150, "subtract", 23, anchor="middle")
text(C2 + 250, y + 50, "residual", 24, "bold", fill=PINK)
bars(C2 + 250, y + 170, [a - b for a, b in zip(MEAS, RIDGE)], PINK, w=12, gap=5, scale=75, op=0.9)
arrow(C2 + 400, y + 170, C2 + 470)
text(C2 + 435, y + 150, "fit", 23, anchor="middle")
kx = C2 + 490
heat(kx, y + 72, 6, PINK, lambda r, c: 0.12 + 0.85 * 2.718 ** (-((r - c) ** 2) / 3), s=14, gap=2)
text(kx + 110, y + 100, "Gaussian kernel", 23, "bold", fill=PINK)
text(kx + 110, y + 128, "between panel", 23)
text(kx + 110, y + 156, "profiles", 23)
text(kx, y + 218, "penalty", 23, "bold")
PEN = ["none", "10", "1", "0.1"]
for i, p in enumerate(PEN):
    bx_ = kx + 100 + i * 66
    rect(bx_, y + 194, 60, 34, PINK, 0.85 if i == 2 else 0.2, INK if i == 2 else None, sw=3.5)
    text(bx_ + 30, y + 219, p, 22, anchor="middle")
text(kx, y + 268, "chosen by 5-fold cross-validation", 23)
arrow(C2 + 870, y + 170, C2 + 940)
text(C2 + 905, y + 150, "add", 23, anchor="middle")
tx = C2 + 960
text(tx, y + 50, "test perturbation", 24, "bold")
RT = [0.5, -0.5, 0.3, 0.6, -0.3, -0.4, 0.3, 0.5, -0.2, 0.3]
CT = [0.15, -0.1, 0.1, 0.12, 0.08, -0.15, -0.08, 0.1, -0.1, 0.06]
for i, (a, c) in enumerate(zip(RT, CT)):
    x = tx + i * 20
    h = abs(a) * 75
    y0 = y + 170
    rect(x, y0 - h if a > 0 else y0, 14, h, ORANGE, 0.9)
    tip = y0 - h if a > 0 else y0 + h
    hc = abs(c) * 75
    rect(x, tip - hc if c > 0 else tip, 14, hc, PINK, 0.95)
line(tx - 4, y + 170, tx + 10 * 20 - 2, y + 170, INK, 2)
rect(tx, y + 250, 22, 22, ORANGE, 0.9); text(tx + 32, y + 269, "ridge prediction", 23)
rect(tx, y + 288, 22, 22, PINK, 0.95); text(tx + 32, y + 307, "predicted residual", 23)

finish(Y, "FigureComparators")
