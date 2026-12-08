"""Panel size method figure: how the panel size K is chosen before any test dataset is analysed, as an SVG schematic
exported to PNG (600 dpi) and PDF.
Rows: leave-one-dataset-out cross-validation, score at 16 panel sizes, mean over the folds, one-standard-error rule.
Marks are schematic; the numbers in d come from numbers.json or panelsize.tsv when present.
Canvas units: 10 per mm, 180 mm wide.
Usage: python3 panelsize_method_figure.py SUMMARY_DIR OUT_DIR"""
import csv, json, math, os, subprocess, sys

S = sys.argv[1] if len(sys.argv) > 2 else ""
F = sys.argv[-1]
W = 1800
INK, GREY, LINE, EMPTY = "#111111", "#8C96A8", "#DCE1EA", "#EEF0F4"
BLUE, RED, GREEN, PURPLE, ORANGE, CYAN, PINK = "#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", "#19D3F3", "#FF6692"
PAL = {"K562": "#636EFA", "RPE1": "#EF553B", "HepG2": "#00CC96", "Jurkat": "#AB63FA", "HCT116": "#FFA15A", "HEK293T": "#19D3F3"}
FONT = "Arial, Helvetica, sans-serif"
# viewBox crop: x from X0, width VW, drawn 180 mm wide; 1 pt = 3.528 units at 1800
X0, VW = 440, 1360
TMIN, TMAX = 22, 31          # 8.2 and 11.6 pt at final size
NOTE = "#595959"            # grey text, contrast 7:1 on white
svg = []
add = svg.append


# ---------------------------------------------------------------- inputs, every value optional
def load_numbers():
    try:
        return json.load(open(os.path.join(S, "numbers.json")))
    except Exception:
        return {}


def load_curve():
    """[(budget, mean, se)] from panelsize.tsv, empty when missing"""
    try:
        with open(os.path.join(S, "panelsize.tsv")) as h:
            return [(int(r["budget"]), float(r["mean"]), float(r["se"])) for r in csv.DictReader(h, delimiter="\t")]
    except Exception:
        return []


N = load_numbers()
CUR = load_curve()
BUDGETS = [r[0] for r in CUR] or [25, 50, 75, 100, 150, 200, 250, 300, 400, 500, 600, 700, 800, 1000, 1200, 1500]
if CUR:
    _top = max(CUR, key=lambda r: (r[1], -r[0]))
    _thr = _top[1] - _top[2]
    _fb = {"panelsize_k_at_max": _top[0], "panelsize_max_mean": _top[1], "panelsize_se_at_max": _top[2],
           "panelsize_threshold": _thr, "panel_k": min(r[0] for r in CUR if r[1] >= _thr)}
else:
    _fb = {}


def num(key):
    v = N.get(key, _fb.get(key))
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


K_AT_MAX, MAXM, SEM, THR, KCH = (num(k) for k in ("panelsize_k_at_max", "panelsize_max_mean", "panelsize_se_at_max", "panelsize_threshold", "panel_k"))


def genes(v):
    return f"{int(round(v)):,}"


def f3(v):
    return f"{v:.3f}"


# ---------------------------------------------------------------- drawing helpers (as in pilot_figure.py)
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


def poly(pts, col, w=3, op=1.0):
    p = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    add(f"<polyline points='{p}' fill='none' stroke='{col}' stroke-width='{w}' stroke-opacity='{op}'/>")


def bars(x, y0, vals, col, w=14, gap=6, scale=60, op=0.85):
    """signed bars from the baseline y0"""
    for i, v in enumerate(vals):
        h = abs(v) * scale
        rect(x + i * (w + gap), y0 - h if v > 0 else y0, w, max(h, 1.5), col, op)
    line(x - 4, y0, x + len(vals) * (w + gap) - gap + 4, y0, INK, 2)


def arrow(x1, y, x2):
    line(x1, y, x2, y, GREY, 4, head=True)


def numdot(cx, cy, k, col=INK):
    circle(cx, cy, 15, "white", 1, col, 2.5)
    text(cx, cy + 7, str(k), 20, "bold", "middle", fill=col)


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
RH = [330, 500, 330, 400]
Y = frames(RH)
HALVES = ["RPE1", "HepG2", "Jurkat", "HCT116", "HEK293T"]
REFS = ["K562"] + HALVES

# ---------------------------------------------------------------- a leave one reference out
y = row_frame(Y, RH, 0, INK, "a  Leave-one-dataset-out", ["Cross-validation: each reference", "dataset with split-half replicates", "is held out in turn as the", "test dataset", "Panel and prediction use the", "other references and K562"])
gx, cw, rh_ = C2 + 40, 125, 44
for i, a in enumerate(REFS):
    text(gx + i * cw + 45, y + 44, a, 23, "bold", "middle", fill=PAL[a])
for f, held in enumerate(HALVES):
    yy = y + 66 + f * rh_
    for i, a in enumerate(REFS):
        x = gx + i * cw
        if a == held:
            for h, lab in enumerate("AB"):
                rect(x + h * 46, yy, 44, 32, "white", 1, PAL[a], "6 4")
                text(x + h * 46 + 22, yy + 24, lab, 20, "bold", "middle", fill=PAL[a])
        else:
            rect(x, yy, 90, 32, PAL[a], 0.8)
lx = gx + 6 * cw + 40
rect(lx, y + 70, 60, 28, GREY, 0.8)
text(lx + 76, y + 92, "reference dataset", 24)
for h, lab in enumerate("AB"):
    rect(lx + h * 31, y + 128, 29, 28, "white", 1, GREY, "6 4")
    text(lx + h * 31 + 14.5, y + 149, lab, 18, "bold", "middle", fill=GREY)
text(lx + 76, y + 150, "held out: test dataset", 24)
text(lx + 76, y + 180, "with replicates A and B", 24)

# ---------------------------------------------------------------- b score at 16 panel sizes
y = row_frame(Y, RH, 1, BLUE, "b  Score at 16 panel sizes", ["One greedy gene order,", "smaller panels are prefixes", "of larger ones", "Prediction from the panel genes", "of replicate A, compared with", "replicate B", "Same evaluation genes", "for every panel size"])
x0, cs, NPN, NEV = C2 + 20, 24, 30, 17
sy = y + 168
for i in range(NPN):
    rect(x0 + i * cs, sy, cs - 3, 30, GREEN, 0.95 - 0.6 * i / NPN)
xe = x0 + NPN * cs + 16
for i in range(NEV):
    rect(xe + i * cs, sy, cs - 3, 30, GREY, 0.4)
line(xe - 9, sy - 12, xe - 9, sy + 42, GREY, 2.5, "6 5")
text(x0, y + 44, "greedy order of the genes measured in the test dataset", 24)
nest = [(2, "25"), (4, "50"), (17, "800"), (NPN, "1,500")]
for lev, (n, lab) in enumerate(nest):
    ly = sy - 14 - lev * 26
    xr = x0 + n * cs - 3
    line(x0, ly, xr, ly, GREEN, 2.5)
    line(xr, ly - 7, xr, ly + 5, GREEN, 2.5)
    text(xr + 8, ly + 6, lab, 20, "bold", fill=GREEN)
text(x0 + 4 * cs + 60, sy - 46, "...", 22, "bold", fill=GREEN)
text(x0, sy + 64, "panel genes, nested sizes", 23)
text(xe, sy + 64, "evaluation genes:", 23)
text(xe, sy + 92, "outside the largest panel", 23)

# pictorial: replicate A on the panel, prediction, comparison with replicate B
by = y + 362
text(x0, by - 62, "replicate A", 24, "bold", fill=RED)
text(x0 + 150, by - 62, "panel genes", 23)
pa = [0.9, -0.4, 0.6, 0.2, -0.8, 0.3, 0.7, -0.5]
bars(x0, by + 30, pa, RED, w=14, gap=6, scale=45, op=0.9)
ax1, ax2 = x0 + 200, x0 + 330
arrow(ax1, by + 30, ax2)
text((ax1 + ax2) / 2, by + 14, "predict", 24, "bold", "middle")
ix = x0 + 370
pi_ = [0.5, -0.7, 0.3, 0.8, -0.3, 0.6, -0.5, 0.4, 0.7, -0.2]
pb = [0.6, -0.6, 0.15, 0.9, -0.4, 0.45, -0.6, 0.3, 0.8, -0.35]
bars(ix, by - 10, pi_, BLUE, w=14, gap=6, scale=40, op=0.9)
text(ix + 215, by - 4, "predicted", 24, "bold", fill=BLUE)
bars(ix, by + 90, pb, INK, w=14, gap=6, scale=40, op=0.55)
text(ix + 215, by + 96, "replicate B", 24, "bold")
text(ix, by - 62, "evaluation genes", 23)
arrow(ix + 330, by + 40, ix + 420)
text(ix + 375, by + 24, "compare", 23, anchor="middle")
fx = ix + 450
text(fx, by - 62, "score of one perturbation", 24, "bold", fill=BLUE)
text(fx + 160, by - 8, "predicted vs replicate B", 24, anchor="middle", fill=BLUE)
line(fx, by + 8, fx + 320, by + 8, INK, 2.5)
text(fx + 160, by + 42, "replicate A vs replicate B", 24, anchor="middle")

# ---------------------------------------------------------------- c mean over five folds
y = row_frame(Y, RH, 2, PURPLE, "c  Mean over five folds", ["One curve per held-out", "reference dataset", "Mean and standard error", "at every panel size"])


def satur(t, a, b, c):
    return a + b * (1 - math.exp(-t / c))


def axes(x, yb, w, h, xl, yl):
    line(x, yb, x + w, yb, INK, 2.5)
    line(x, yb, x, yb - h, INK, 2.5)
    text(x + w / 2, yb + 32, xl, 23, anchor="middle")
    text(x, yb - h - 14, yl, 23)


px, pyb, pw, ph = C2 + 40, y + 250, 320, 170
axes(px, pyb, pw, ph, "panel size", "score")
fold = {"RPE1": (0.10, 0.55, 0.35), "HepG2": (0.06, 0.58, 0.40), "Jurkat": (0.08, 0.68, 0.38), "HCT116": (0.14, 0.82, 0.30), "HEK293T": (0.11, 0.63, 0.42)}
T = [i / 15 for i in range(16)]
for a, (p0, p1, p2) in fold.items():
    poly([(px + 10 + t * (pw - 20), pyb - ph * satur(t, p0, p1, p2)) for t in T], PAL[a], 3, 0.9)
for j, a in enumerate(HALVES):
    rect(px + pw + 24, y + 70 + j * 32, 20, 6, PAL[a], 0.9)
    text(px + pw + 52, y + 80 + j * 32, a, 22)
arrow(px + pw + 170, pyb - 90, px + pw + 250)
text(px + pw + 210, pyb - 106, "average", 23, anchor="middle")
mx = px + pw + 290
axes(mx, pyb, pw, ph, "panel size", "mean score")
mean = [sum(satur(t, *fold[a]) for a in HALVES) / 5 for t in T]
pts = [(mx + 10 + t * (pw - 20), pyb - ph * m) for t, m in zip(T, mean)]
poly(pts, PURPLE, 3)
for (xx, yy), t in zip(pts, T):
    e = ph * (0.035 + 0.025 * min(1, t * 3))
    line(xx, yy - e, xx, yy + e, PURPLE, 2)
    circle(xx, yy, 6, PURPLE)
lgx = mx + pw + 40
circle(lgx + 8, y + 90, 6, PURPLE); text(lgx + 30, y + 98, "mean of five folds", 23)
line(lgx + 8, y + 122, lgx + 8, y + 150, PURPLE, 2); text(lgx + 30, y + 144, "standard error", 23)

# ---------------------------------------------------------------- d one-standard-error rule
y = row_frame(Y, RH, 3, GREEN, "d  One-standard-error rule", ["Largest mean minus its", "standard error: threshold", "Chosen panel size: the", "smallest size whose mean", "reaches the threshold"])
nb = len(BUDGETS)
imax = BUDGETS.index(int(K_AT_MAX)) if K_AT_MAX is not None and int(K_AT_MAX) in BUDGETS else nb - 1
ic = BUDGETS.index(int(KCH)) if KCH is not None and int(KCH) in BUDGETS else max(1, round(0.75 * (nb - 1)))
ic = min(max(ic, 1), imax)
fy = [satur(i / (nb - 1), 0.0, 1.3, 0.7) for i in range(nb)]
for i in range(imax + 1, nb):                        # stylised decline after the largest mean
    fy[i] = fy[imax] - 0.02 * (i - imax)
thr = (fy[ic - 1] + fy[ic]) / 2 if ic > 0 else fy[0] - 0.05
lo, hi = min(fy) - 0.05, fy[imax] + 0.05
dx, dyb, dw, dh = C2 + 60, y + 330, 640, 260
Yv = lambda v: dyb - dh * (v - lo) / (hi - lo)
Xv = lambda i: dx + 20 + i * (dw - 40) / (nb - 1)
line(dx, dyb, dx + dw, dyb, INK, 2.5)
line(dx, dyb, dx, dyb - dh - 10, INK, 2.5)
text(dx, dyb - dh - 22, "mean score", 23)
text(dx + dw + 12, dyb + 8, "panel size", 23)
poly([(Xv(i), Yv(v)) for i, v in enumerate(fy)], GREY, 2.5, 0.8)
ty = Yv(thr)
line(dx, ty, Xv(imax), ty, ORANGE, 3, "10 7")
for i, v in enumerate(fy):
    if i == ic:
        circle(Xv(i), Yv(v), 11, GREEN, 1, INK, 2)
    elif i == imax:
        circle(Xv(i), Yv(v), 9, INK)
    else:
        circle(Xv(i), Yv(v), 7, "white" if v < thr else GREY, 1, GREY, 2.5)
# standard error at the largest mean, down to the threshold
sx = Xv(imax) + 26
line(sx, Yv(fy[imax]), sx, ty, ORANGE, 3)
line(sx - 8, Yv(fy[imax]), sx + 8, Yv(fy[imax]), ORANGE, 3)
line(sx - 8, ty, sx + 8, ty, ORANGE, 3)
numdot(Xv(imax), Yv(fy[imax]) - 34, 1)
numdot(sx + 30, (Yv(fy[imax]) + ty) / 2, 2, ORANGE)
numdot(Xv(ic), Yv(fy[ic]) - 34, 3, GREEN)
line(Xv(ic), Yv(fy[ic]) + 13, Xv(ic), dyb, GREEN, 2.5, "6 5")
for i, lab in ((0, genes(BUDGETS[0])), (nb - 1, genes(BUDGETS[-1]))):
    text(Xv(i), dyb + 30, lab, 22, anchor="middle")
text(dx + 20, ty - 12, "threshold", 22, fill=ORANGE)
# key, no result values
kx = dx + dw + 140
rows_ = [(1, INK, "largest mean", None), (2, ORANGE, "minus its standard error", None),
         (3, GREEN, "smallest size at or above", "the threshold")]
ky = y + 76
for k, col, a_, b_ in rows_:
    numdot(kx + 15, ky - 8, k, col)
    text(kx + 46, ky, a_, 24)
    if b_:
        text(kx + 46, ky + 30, b_, 24)
    ky += 88

finish(Y, "FigurePanelSizeMethod")
