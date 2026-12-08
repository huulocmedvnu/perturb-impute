"""Figure 1: the proposed method and its computation as an SVG schematic, exported to PNG (600 dpi) and PDF.
One row per step: input (left), a pictogram of the computation (middle), the output (right).
Numbers in the output plots come from numbers.json of summarize.py.
Canvas units: 10 per mm, 180 mm wide.
Usage: python3 method_figure.py SUMMARY_DIR OUT_DIR"""
import json, math, os, random, subprocess, sys

N = json.load(open(os.path.join(sys.argv[1], "numbers.json")))
F = sys.argv[2]
K = str(N["panel_k"]) if "panel_k" in N else "K"
W = 1800
INK, GREY, LINE, EMPTY = "#111111", "#8C96A8", "#DCE1EA", "#EEF0F4"
BLUE, RED, GREEN, PURPLE, ORANGE, CYAN = "#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", "#19D3F3"
FONT = "Arial, Helvetica, sans-serif"
# viewBox crop: x from X0, width VW, drawn 180 mm wide; 1 pt = 3.528 units at 1800
X0, VW = 460, 1340
TMIN, TMAX = 22, 31          # 8.3 and 11.8 pt at final size
NOTE = "#595959"            # grey text, contrast 7:1 on white
svg = []
add = svg.append


def text(x, y, s, size=26, weight="normal", anchor="start", fill=INK, italic=False):
    size = min(max(size, TMIN), TMAX)
    fill = fill if fill == 'white' else (NOTE if fill in (GREY, NOTE) else INK)
    st = " font-style='italic'" if italic else ""
    add(f"<text x='{x:.1f}' y='{y:.1f}' font-family='{FONT}' font-size='{size}' font-weight='{weight}' "
        f"text-anchor='{anchor}' fill='{fill}'{st}>{s}</text>")


def line(x1, y1, x2, y2, col=INK, w=3, dash=None, head=False):
    d = f" stroke-dasharray='{dash}'" if dash else ""
    h = " marker-end='url(#ah)'" if head else ""
    add(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{col}' stroke-width='{w}'{d}{h}/>")


def rect(x, y, w, h, fill, op=1.0, stroke=None):
    s = f" stroke='{stroke}' stroke-width='2'" if stroke else ""
    add(f"<rect x='{x:.1f}' y='{y:.1f}' width='{w:.1f}' height='{h:.1f}' fill='{fill}' fill-opacity='{op}'{s}/>")


def grid(x, y, rows, cols, fill, s=14, gap=3):
    """matrix of cells; fill(r, c) gives (colour, opacity) or None for an empty cell"""
    for r in range(rows):
        for c in range(cols):
            f = fill(r, c)
            if f is None:
                rect(x + c * (s + gap), y + r * (s + gap), s, s, EMPTY)
            else:
                rect(x + c * (s + gap), y + r * (s + gap), s, s, f[0], f[1])


def axes(x0, y0, w, h, xlab=None, ylab=None, ydx=16):
    line(x0, y0, x0 + w, y0, INK, 2.5); line(x0, y0, x0, y0 - h, INK, 2.5)
    if xlab:
        text(x0 + w / 2, y0 + 56, xlab, 24, anchor="middle")
    if ylab:
        add(f"<text transform='translate({x0 - ydx},{y0 - h / 2}) rotate(-90)' font-family='{FONT}' font-size='24' "
            f"text-anchor='middle' fill='{INK}'>{ylab}</text>")


add("<svg xmlns='http://www.w3.org/2000/svg' width='180mm' height='@HMM@mm' viewBox='@X0@ 0 @VW@ @H@'>")
add(f"<defs><marker id='ah' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='4' markerHeight='4' orient='auto'>"
    f"<path d='M0,0 L10,5 L0,10 Z' fill='{GREY}'/></marker></defs>")
add("<rect width='1800' height='@H@' fill='white'/>")
C1, C2, C3 = 40, 540, 1270
text(C2 + 10, 58, "Computation", 28, "bold"); text(C3, 58, "Output", 28, "bold")
RH, Y0 = 315, 80


def row_frame(k, title):
    """panel letter and a short label on a header line; returns the top of the drawing area"""
    y = Y0 + k * RH
    text(C2 - 62, y + 44, "abcde"[k], 31, "bold")
    text(C2 + 10, y + 44, title, 27, "bold")
    if k:
        line(C2 - 62, y, W - 40, y, LINE, 2)
    return y + 40


PANEL = (1, 4, 7, 10, 13)          # panel columns in the toy matrices
NC = 16

# ---------------------------------------------------------------- 1 panel
y = row_frame(0, "Panel choice")
random.seed(4)
for k, col in enumerate((CYAN, PURPLE, BLUE)):
    ox, oy = C2 + 10 + k * 18, y + 40 + k * 18
    rect(ox - 6, oy - 6, NC * 13 + 9, 8 * 13 + 9, "white", 1, LINE)
    grid(ox, oy, 8, NC, lambda r, c: (col, 0.25 + 0.6 * random.random()), s=10, gap=3)
gx = C2 + 10 + 2 * 18
for c in PANEL:
    rect(gx + c * 13 - 2, y + 40 + 36 - 4, 14, 8 * 13 + 4, "none", 1, BLUE)
text(C2 + 10, y + 225, "perturbations x genes, z-scores", 23)
line(C2 + 290, y + 120, C2 + 350, y + 120, GREY, 4, head=True)
text(C2 + 370, y + 112, "greedy gene", 24)
text(C2 + 370, y + 142, "selection", 24)
text(C2 + 370, y + 192, "optional: per-read cost", 24)
# output: a strip of 500 genes
ox = C3 + 20
grid(ox, y + 80, 1, 20, lambda r, c: (BLUE, 1.0) if c % 4 == 1 else None, s=14, gap=4)
text(ox, y + 135, f"panel of {K} genes", 24)

# ---------------------------------------------------------------- 2 screen
y = row_frame(1, "Panel-only screen of the test dataset")
mx, my = C2 + 10, y + 40
grid(mx, my, 10, NC, lambda r, c: (RED, 0.35 + 0.5 * ((r * 7 + c * 3) % 5) / 4) if c in PANEL else None, s=14, gap=3)
text(mx, my + 200, "perturbations x genes", 23)
line(C2 + 300, y + 125, C2 + 360, y + 125, GREY, 4, head=True)
text(C2 + 380, y + 110, "panel genes measured", 24, fill=RED)
text(C2 + 380, y + 140, "other genes unknown", 24, fill=GREY)
grid(C3 + 20, y + 70, 1, 20, lambda r, c: (RED, 0.8) if c % 4 == 1 else None, s=14, gap=4)
text(C3 + 20, y + 125, "panel profile of", 24)
text(C3 + 20, y + 155, "every perturbation", 24)

# ---------------------------------------------------------------- 3 pilot
y = row_frame(2, "Calibration set")
random.seed(9)
strength = sorted((random.random() ** 2 for _ in range(14)), reverse=True)
bx, by = C2 + 10, y + 210
for i, v in enumerate(strength):
    rect(bx + i * 20, by - 20 - 130 * v, 15, 20 + 130 * v, GREEN if i < 4 else GREY, 0.9 if i < 4 else 0.45)
line(bx - 4, by, bx + 14 * 20, by, INK, 2.5)
text(bx, by + 30, "panel response magnitude, ranked", 23)
line(C2 + 300, y + 125, C2 + 360, y + 125, GREY, 4, head=True)
grid(C2 + 380, y + 60, 4, NC, lambda r, c: (GREEN, 0.4 + 0.5 * ((r * 5 + c * 7) % 4) / 3), s=12, gap=3)
text(C2 + 380, y + 150, "largest responders,", 24)
text(C2 + 380, y + 180, "all genes", 24)
# output: normalised r of selected and random calibration sets of 100
bx, by, bh = C3 + 50, y + 210, 150
axes(bx, by, 250, bh, ylab="normalised r")
for i, (lab, v, col) in enumerate((("largest", N["median_method_100"], GREEN), ("random", N["median_random_100"], GREY))):
    rect(bx + 30 + i * 110, by - v * bh / 1.2, 70, v * bh / 1.2, col, 0.85)
    text(bx + 65 + i * 110, by + 30, lab, 24, anchor="middle")
text(bx + 270, by - 90, "calibration", 24)
text(bx + 270, by - 60, "sets of 100", 24)

# ---------------------------------------------------------------- 4 predictor
y = row_frame(3, "Predictor")
sx, sy, s = C2 + 10, y + 50, 110
random.seed(2)
for k, (col, lab) in enumerate(((BLUE, "reference"), (GREEN, "calibration"))):
    ox = sx + k * 180
    grid(ox, sy, 6, 6, lambda r, c: (col, 0.9 if r == c else 0.15 + 0.5 * random.random()), s=16, gap=2)
    text(ox + 53, sy + 140, lab, 24, anchor="middle", fill=col)
text(sx + 135, sy + 62, "+", 34, anchor="middle")
line(sx + 120, sy + 175, sx + 300, sy + 175, INK, 2.5)
add(f"<circle cx='{sx + 120 + 0.7 * 180:.1f}' cy='{sy + 175}' r='10' fill='{PURPLE}'/>")
text(sx + 210, sy + 205, "shrinkage intensity", 23, anchor="middle", fill=PURPLE)
line(C2 + 380, y + 125, C2 + 440, y + 125, GREY, 4, head=True)
grid(C2 + 460, sy, 6, 6, lambda r, c: (PURPLE, 0.9 if r == c else 0.15 + 0.5 * random.random()), s=16, gap=2)
text(C2 + 513, sy + 140, "shrunk covariance", 24, anchor="middle", fill=PURPLE)
# output: ridge from panel genes to other genes
ox, oy = C3 + 30, y + 70
for i in range(5):
    add(f"<circle cx='{ox}' cy='{oy + i * 34}' r='11' fill='{RED}'/>")
for j in range(8):
    add(f"<circle cx='{ox + 240}' cy='{oy - 15 + j * 24}' r='9' fill='{ORANGE}'/>")
for i in range(5):
    for j in range(8):
        line(ox + 12, oy + i * 34, ox + 230, oy - 15 + j * 24, PURPLE, 1.2)
text(ox, oy + 185, "panel genes", 24, fill=RED)
text(ox + 240, oy + 185, "other genes", 24, anchor="middle", fill=ORANGE)
text(ox + 290, oy + 70, "ridge", 24)
text(ox + 290, oy + 100, "regression", 24)

# ---------------------------------------------------------------- 5 impute and evaluate
y = row_frame(4, "Prediction and evaluation")
ex, ey = C2 + 10, y + 50
for k, (lab, col, op) in enumerate((("predicted", ORANGE, 0.75), ("replicate A", RED, 0.45), ("replicate B", INK, 0.35))):
    grid(ex, ey + k * 26, 1, 10, lambda r, c: (col, op), s=18, gap=3)
    text(ex + 220, ey + 16 + k * 26, lab, 23, fill=col if col != INK else INK)
fx = C2 + 400
text(fx + 145, y + 44, "normalised r", 24, anchor="middle")
text(fx + 145, y + 84, "predicted vs replicate B", 22, anchor="middle", fill=ORANGE)
line(fx, y + 98, fx + 290, y + 98, INK, 2.5)
text(fx + 145, y + 128, "replicate A vs replicate B", 22, anchor="middle", fill=RED)
# output: normalised r by calibration set size
bx, by, bh, bw = C3 + 50, y + 220, 160, 300
axes(bx, by, bw, bh, ylab="normalised r", ydx=42)
ns = [25, 50, 100, 200, 400]
px = lambda i: bx + 25 + i * (bw - 50) / 4
py = lambda v: by - v / 1.3 * bh
for key, col, dash, fill in (("method", ORANGE, "", ORANGE), ("random", GREY, " stroke-dasharray='10 7'", "white")):
    v = [N[f"median_{key}_{n}"] for n in ns]
    add("<polyline points='" + " ".join(f"{px(i):.1f},{py(x):.1f}" for i, x in enumerate(v)) + f"' fill='none' stroke='{col}' stroke-width='4'{dash}/>")
    for i, x in enumerate(v):
        add(f"<circle cx='{px(i):.1f}' cy='{py(x):.1f}' r='7' fill='{fill}' stroke='{col}' stroke-width='3'/>")
line(bx, py(N["median_atlas_only"]), bx + bw, py(N["median_atlas_only"]), BLUE, 3, "8 6")
line(bx, py(1), bx + bw, py(1), NOTE, 2, "3 5")
for i, n in enumerate(ns):
    text(px(i), by + 30, str(n), 23, anchor="middle")
text(bx + bw / 2, by + 58, "calibration perturbations", 24, anchor="middle")
text(bx + bw + 14, py(N["median_method_400"]) + 8, "largest", 24, fill=ORANGE)
text(bx + bw + 14, py(N["median_random_400"]) + 30, "random", 24, fill=GREY)
text(bx + bw + 14, py(N["median_atlas_only"]) + 8, "no calibration", 22, fill=BLUE)
text(bx + bw + 14, py(N["median_atlas_only"]) + 32, "set", 22, fill=BLUE)
text(bx - 8, py(1) + 8, "1", 23, anchor="end")

y_end = Y0 + 5 * RH + 30
line(C3 - 30, 30, C3 - 30, y_end - 10, LINE, 3)
add("</svg>")
Hf = y_end + 10
out = "\n".join(svg).replace("@HMM@", f"{Hf / VW * 180:.1f}").replace("@X0@", str(X0)).replace("@VW@", str(VW)).replace("@H@", str(Hf))
os.makedirs(F, exist_ok=True)
p = os.path.join(F, "FigureOverview.svg")
open(p, "w").write(out + "\n")
subprocess.run(["rsvg-convert", "-w", str(round(180 / 25.4 * 600)), "-b", "white", "-o", os.path.join(F, "FigureOverview.png"), p], check=True)
subprocess.run(["rsvg-convert", "-f", "pdf", "-o", os.path.join(F, "FigureOverview.pdf"), p], check=True)
print("wrote", p)
