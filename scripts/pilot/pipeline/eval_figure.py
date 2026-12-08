"""Evaluation figure: test split, reproducible perturbations, residual profiles, the replicate-normalised correlation and the
differential expression calls, as an SVG schematic exported to PNG (600 dpi) and PDF. Marks are schematic, counts of reproducible
perturbations and the split-half sign discordance from numbers.json.
Canvas units: 10 per mm, 180 mm wide.
Usage: python3 eval_figure.py SUMMARY_DIR OUT_DIR"""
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
RH = [300, 370, 330, 470]
Y = frames(RH)

# ---------------------------------------------------------------- a test split
y = row_frame(Y, RH, 0, ORANGE, "a  Test split", ["30% of target genes held out", "as the test split, 3 splits", "Patient cohorts: 10 splits,", "grouped by patient"])
rnd = random.Random(2)
text(C2 + 10, y + 44, "target genes", 24, "bold")
for s_ in range(3):
    tst = set(rnd.sample(range(20), 6))
    yy = y + 66 + s_ * 44
    text(C2 + 10, yy + 26, f"split {s_ + 1}", 24)
    for i in range(20):
        rect(C2 + 110 + i * 26, yy, 21, 32, ORANGE if i in tst else GREY, 0.9 if i in tst else 0.35)
rect(C2 + 110, y + 220, 22, 22, ORANGE, 0.9); text(C2 + 142, y + 239, "test split", 24, fill=ORANGE)
rect(C2 + 330, y + 220, 22, 22, GREY, 0.35); text(C2 + 362, y + 239, "available for calibration", 24)
px = C2 + 760
text(px, y + 44, "patient cohorts", 24, "bold")
tp = {1, 4, 6}
for p in range(8):
    x0 = px + p * 62
    col = ORANGE if p in tp else GREY
    circle(x0 + 20, y + 80, 12, col, 0.9 if p in tp else 0.5)
    add(f"<path d='M{x0 + 2},{y + 122} Q{x0 + 20},{y + 88} {x0 + 38},{y + 122} Z' fill='{col}' fill-opacity='{0.9 if p in tp else 0.5}'/>")
    for j in range((p % 3) + 1):
        rect(x0 + 8, y + 134 + j * 28, 24, 22, col, 0.9 if p in tp else 0.35)
text(px, y + 239, "all profiles of a patient on one side", 24)

# ---------------------------------------------------------------- b responders and specific response
y = row_frame(Y, RH, 1, PURPLE, "b  Residual profiles", ["Evaluation genes: genes", "outside the panel", "Reproducible perturbation:", "replicates A and B correlate", "at least 0.2", "Residual: top 10 principal", "components removed"])
prof = [0.9, -0.4, 0.6, 0.2, -0.8, 0.3, 0.7, -0.2]
x0 = C2 + 10
text(x0, y + 44, "test perturbation", 24, "bold", fill=PURPLE)
bars(x0, y + 120, prof, RED, w=14, gap=8, scale=45, op=0.9)
text(x0 + 185, y + 126, "A", 24, fill=RED)
bars(x0, y + 230, [v * 0.85 + 0.1 for v in prof], INK, w=14, gap=8, scale=45, op=0.55)
text(x0 + 185, y + 236, "B", 24)
text(x0, y + 310, "evaluation genes", 23)
mx = C2 + 300
text(mx, y + 44, "replicate A, all test perturbations", 24, "bold")
heat(mx, y + 66, 9, RED, lambda r, c: 0.3 + 0.55 * ((r * 7 + c * 5) % 6) / 5, s=13, gap=3, m=12)
arrow(mx + 205, y + 140, mx + 265)
sx = mx + 285
for k in range(4):
    yy = y + 76 + k * 34
    if k == 3:
        text(sx + 80, yy + 12, "...", 26, anchor="middle")
        continue
    for i in range(10):
        v = 0.25 + 0.6 * ((i * (k + 3) + k) % 5) / 4
        rect(sx + i * 16, yy, 13, 22, GREY, v)
text(sx, y + 240, "top 10 principal", 23)
text(sx, y + 268, "components", 23)
arrow(sx + 185, y + 140, sx + 245)
ex = sx + 270
bars(ex, y + 110, prof, GREY, w=14, gap=8, scale=40, op=0.45)
text(ex + 185, y + 116, "response", 23)
spec = [0.5, 0.15, -0.35, 0.1, -0.2, 0.45, 0.05, -0.4]
bars(ex, y + 220, spec, PURPLE, w=14, gap=8, scale=40, op=0.9)
text(ex + 185, y + 228, "residual", 23, fill=PURPLE)
text(ex, y + 300, "top 10 PCs removed", 23)

# ---------------------------------------------------------------- c ratio
y = row_frame(Y, RH, 2, ORANGE, "c  Replicate-normalised\ncorrelation", ["Correlation of the predicted", "profile with replicate B,", "divided by the correlation", "of replicate A with", "replicate B, on residuals"])


def strip(x, yy, col, op, n=5):
    for i in range(n):
        rect(x + i * 20, yy, 16, 22, col, op)


fx = C2 + 10
text(fx, y + 44, "one reproducible perturbation", 24, "bold")
strip(fx, y + 76, ORANGE, 0.8, 4); text(fx + 92, y + 94, "predicted", 23, fill=ORANGE)
text(fx + 240, y + 94, "vs", 23)
strip(fx + 275, y + 76, INK, 0.5, 4); text(fx + 367, y + 94, "replicate B", 23)
line(fx, y + 122, fx + 500, y + 122, INK, 2.5)
strip(fx, y + 140, RED, 0.6, 4); text(fx + 92, y + 158, "replicate A", 23, fill=RED)
text(fx + 240, y + 158, "vs", 23)
strip(fx + 275, y + 140, INK, 0.5, 4); text(fx + 367, y + 158, "replicate B", 23)
text(fx, y + 214, "correlation on residuals", 23)
text(fx, y + 244, "over the evaluation genes", 23)
arrow(C2 + 530, y + 140, C2 + 570)
ax = C2 + 590
text(ax, y + 44, "reproducible test perturbations", 24, "bold")
rnd = random.Random(6)
for s_ in range(3):
    yy = y + 90 + s_ * 52
    text(ax, yy + 8, f"split {s_ + 1}", 23)
    vals = sorted(rnd.gauss(0.5 + 0.05 * s_, 0.18) for _ in range(13))
    for v in vals:
        circle(ax + 90 + v * 250, yy, 7, ORANGE, 0.45)
    m = vals[6]
    line(ax + 90 + m * 250, yy - 16, ax + 90 + m * 250, yy + 16, INK, 4)
text(ax + 90, y + 270, "tick: median of the split", 23)
arrow(ax + 370, y + 142, ax + 420)
cxx = ax + 450
for k in range(3):
    line(cxx + 10, y + 78 + k * 52, cxx + 10, y + 102 + k * 52, INK, 4)
line(cxx + 26, y + 142, cxx + 62, y + 142, GREY, 3, head=True)
circle(cxx + 84, y + 142, 14, ORANGE, 0.95)
text(cxx - 10, y + 270, "mean over splits", 23)

# ---------------------------------------------------------------- d DE calls
y = row_frame(Y, RH, 3, RED, "d  Differential expression", ["Calls: top genes by absolute", "prediction, as many as", "replicate A has beyond", "z-score 4", "Recall against replicate B,", "beyond 4", "Sign discordance: replicate B", "beyond 3, other direction", "Split-half sign discordance:", "replicate A in place of the", "prediction"])
G = 9
A_ = [5.2, -1.0, 4.6, 0.8, -4.4, 1.5, -0.6, 2.2, -2.8]
P_ = [3.0, -0.6, 2.6, 0.5, -2.2, 1.1, 0.3, 2.4, -0.9]
B_ = [4.8, -1.4, 3.6, 0.2, -5.0, 2.0, -0.4, -3.4, -1.0]
calls = sorted(range(G), key=lambda i: -abs(P_[i]))[:sum(abs(v) > 4 for v in A_)]
sc_ = 24
Y0 = y + 200


def zplot(x, title, vals, col, thr, mark=None, tcol=INK):
    text(x, y + 44, title, 24, "bold", fill=tcol)
    for t in thr:
        for sgn in (1, -1):
            line(x - 6, Y0 - sgn * t * sc_, x + G * 26 + 2, Y0 - sgn * t * sc_, GREY, 2, "6 5")
        if t == 4:
            text(x + G * 26 + 8, Y0 - t * sc_ + 8, "4", 23, fill=GREY)
            text(x + G * 26 + 8, Y0 + t * sc_ + 8, "-4", 23, fill=GREY)
        else:
            text(x - 12, Y0 - t * sc_ + 8, "3", 23, anchor="end", fill=GREY)
            text(x - 12, Y0 + t * sc_ + 8, "-3", 23, anchor="end", fill=GREY)
    for i, v in enumerate(vals):
        h = abs(v) * sc_
        on = mark(i) if mark else True
        rect(x + i * 26, Y0 - h if v > 0 else Y0, 18, max(h, 1.5), col, 0.9 if on else 0.3)
    line(x - 6, Y0, x + G * 26 + 2, Y0, INK, 2)


zplot(C2 + 10, "replicate A", A_, RED, [4], lambda i: abs(A_[i]) > 4, RED)
text(C2 + 10, y + 395, f"{len(calls)} genes beyond 4", 23, fill=RED)
arrow(C2 + 290, Y0, C2 + 335)
zplot(C2 + 355, "predicted", P_, ORANGE, [], lambda i: i in calls, ORANGE)
text(C2 + 355, y + 395, f"top {len(calls)} by size: calls", 23, fill=ORANGE)
arrow(C2 + 600, Y0, C2 + 645)
zplot(C2 + 700, "replicate B", B_, INK, [3, 4], lambda i: abs(B_[i]) > 3)
text(C2 + 700, y + 395, "checked calls", 23)
for i in calls:
    xb = C2 + 700 + i * 26 + 9
    opp = P_[i] * B_[i] < 0 and abs(B_[i]) > 3
    found = abs(B_[i]) > 4 and P_[i] * B_[i] > 0
    if opp or found:
        circle(xb, y + 350, 10, PINK if opp else GREEN)
ox = C2 + 1010
text(ox, y + 44, "per call", 24, "bold")
circle(ox + 12, y + 84, 11, GREEN); text(ox + 32, y + 92, "found", 24, fill=GREEN)
text(ox + 32, y + 120, "replicate B", 23)
text(ox + 32, y + 146, "beyond 4", 23)
circle(ox + 12, y + 186, 11, PINK); text(ox + 32, y + 194, "discordant", 24, fill=PINK)
text(ox + 32, y + 222, "replicate B", 23)
text(ox + 32, y + 248, "beyond 3", 23)
fl = (N.get("rep_floor_min"), N.get("rep_floor_max"))
text(ox, y + 300, "split-half sign", 24, "bold")
text(ox, y + 330, "discordance", 24, "bold")
text(ox, y + 360, "replicate A vs B", 23)

finish(Y, "FigureEval")
