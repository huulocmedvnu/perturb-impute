"""Cost figure: the sequencing cost of the proposed method and of the shallow comparator, as an SVG schematic exported to PNG (600 dpi)
and PDF. Marks are schematic, read shares and costs from numbers.json when present.
Canvas units: 10 per mm, 180 mm wide.
Usage: python3 cost_figure.py SUMMARY_DIR OUT_DIR"""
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
RH = [290, 400, 400, 300]
Y = frames(RH)


def reads(x, y, n, panel, cols=12, keep=None):
    """a pile of reads as short bars; panel(i) marks reads on panel genes, keep(i) False draws a dropped read"""
    for i in range(n):
        r, c = divmod(i, cols)
        xx, yy = x + c * 30, y + r * 18
        if keep is not None and not keep(i):
            rect(xx, yy, 24, 8, EMPTY)
        else:
            rect(xx, yy, 24, 8, BLUE if panel(i) else GREY, 0.9 if panel(i) else 0.45)


rnd = random.Random(1)
PAN = set(rnd.sample(range(72), 14))

# ---------------------------------------------------------------- a read share
y = row_frame(Y, RH, 0, BLUE, "a  Read share of the panel", ["Share of the reads that fall", "on the panel genes,", "measured in control cells"])
cx, cy = C2 + 70, y + 140
circle(cx, cy, 52, GREY, 0.18, GREY, 2.5)
circle(cx + 8, cy - 4, 18, GREY, 0.45)
text(cx, y + 240, "control cell", 23, anchor="middle")
arrow(C2 + 140, cy, C2 + 200)
reads(C2 + 220, y + 80, 72, lambda i: i in PAN)
text(C2 + 220, y + 240, "reads of all genes", 23)
arrow(C2 + 590, cy, C2 + 650)
bx = C2 + 670
share = len(PAN) / 72
rect(bx, cy - 20, 400, 40, "white", 1, INK, sw=2)
rect(bx, cy - 20, 400 * share, 40, BLUE, 0.9)
text(bx, cy - 36, "panel genes", 24, fill=BLUE)
text(bx + 400, cy - 36, "all reads", 24, anchor="end")
text(bx, cy + 60, "panel read share", 23)

# ---------------------------------------------------------------- b panel design
y = row_frame(Y, RH, 1, GREEN, "b  Proposed method", ["Calibration perturbations:", "whole transcriptome", "All other perturbations:", "panel reads only", "Cost relative to whole", "transcriptome for every", "perturbation"])
NP_, NPIL = 12, 3
x0, y0 = C2 + 10, y + 70
text(x0, y + 44, "perturbations", 24, "bold")
FULL = 260
for i in range(NP_):
    yy = y0 + i * 24
    pil = i < NPIL
    rect(x0, yy, 18, 18, GREEN if pil else RED, 0.9)
    rect(x0 + 40, yy + 3, FULL if pil else FULL * share, 12, GREEN if pil else BLUE, 0.85)
    rect(x0 + 40, yy + 3, FULL, 12, "none", 1, LINE, sw=1.5)
text(x0 + 40 + FULL + 16, y0 + 30, "calibration: all reads", 23, fill=GREEN)
text(x0 + 40 + FULL + 16, y0 + 7 * 24 + 6, "others: panel", 23, fill=BLUE)
text(x0 + 40 + FULL + 16, y0 + 7 * 24 + 36, "reads only", 23, fill=BLUE)
text(x0, y0 + NP_ * 24 + 30, "bar length: reads of each perturbation", 23)
arrow(C2 + 730, y + 200, C2 + 780)
# budget bar: the row bars laid end to end
BB = 400
bx = C2 + 810
fp = NPIL / NP_
fo = (NP_ - NPIL) / NP_ * share
text(bx, y + 160, "budget", 24, "bold")
rect(bx, y + 180, BB * fp, 40, GREEN, 0.85)
rect(bx + BB * fp, y + 180, BB * fo, 40, BLUE, 0.85)
rect(bx, y + 180, BB, 40, "none", 1, INK, sw=2)
text(bx + BB, y + 130, "whole transcriptome,", 23, anchor="end")
text(bx + BB, y + 160, "every perturbation", 23, anchor="end")
line(bx + BB, y + 172, bx + BB, y + 228, INK, 3)
text(bx, y + 262, "calibration set", 23, fill=GREEN)
text(bx, y + 292, "panel reads", 23, fill=BLUE)

# ---------------------------------------------------------------- c shallow comparator
y = row_frame(Y, RH, 2, ORANGE, "c  Comparator: shallow", ["Every perturbation sequenced", "whole transcriptome at", "a lower depth", "Simulated by keeping each", "read at random with a fixed", "probability: 5, 10, 20, 30", "or 50%"])
KEEP = 0.2
rk = random.Random(4)
kept = {i for i in range(72) if rk.random() < KEEP}
text(C2 + 10, y + 44, "reads of one cell", 24, "bold")
reads(C2 + 10, y + 70, 72, lambda i: False, keep=lambda i: i in kept)
for i in range(72):
    if i in kept:
        r, c = divmod(i, 12)
        rect(C2 + 10 + c * 30, y + 70 + r * 18, 24, 8, ORANGE, 0.95)
rect(C2 + 10, y + 200, 24, 8, ORANGE, 0.95); text(C2 + 44, y + 210, "kept", 23, fill=ORANGE)
rect(C2 + 140, y + 200, 24, 8, EMPTY); text(C2 + 174, y + 210, "dropped", 23)
text(C2 + 10, y + 250, "example: one read in five kept", 23)
x0, y0 = C2 + 420, y + 70
text(x0, y + 44, "perturbations", 24, "bold")
for i in range(NP_):
    yy = y0 + i * 24
    rect(x0, yy, 18, 18, ORANGE, 0.9)
    rect(x0 + 40, yy + 3, FULL * KEEP, 12, ORANGE, 0.85)
    rect(x0 + 40, yy + 3, FULL, 12, "none", 1, LINE, sw=1.5)
arrow(C2 + 730, y + 200, C2 + 780)
bx = C2 + 810
text(bx, y + 160, "budget", 24, "bold")
rect(bx, y + 180, BB * KEEP, 40, ORANGE, 0.85)
rect(bx, y + 180, BB, 40, "none", 1, INK, sw=2)
line(bx + BB, y + 172, bx + BB, y + 228, INK, 3)
text(bx, y + 262, "kept share of reads", 23, fill=ORANGE)
text(bx, y + 310, "kept share", 24, "bold")
for k, p in enumerate((5, 10, 20, 30, 50)):
    xx = bx + k * 80
    rect(xx, y + 330, 60 * p / 50, 18, ORANGE, 0.85)
    rect(xx, y + 330, 60, 18, "none", 1, LINE, sw=1.5)
    text(xx, y + 375, f"{p}%", 23)

# ---------------------------------------------------------------- d read-aware panel
y = row_frame(Y, RH, 3, PURPLE, "d  Read-cost-weighted panel", ["Genes scored per read", "when the panel is chosen", "Same cost computation", "as in b"])
SETS = (("panel", BLUE, [("RPL19", 0.95), ("MT-CO1", 0.9), ("gene X", 0.08), ("gene Y", 0.05)]),
        ("read-cost-weighted panel", PURPLE, [("gene X", 0.08), ("gene Y", 0.05), ("gene Z", 0.1), ("gene W", 0.06)]))
for k, (lab, col, genes) in enumerate(SETS):
    x0 = C2 + 10 + k * 470
    text(x0, y + 44, lab, 24, "bold", fill=col)
    for j, (g, r) in enumerate(genes):
        yy = y + 66 + j * 40
        text(x0 + 100, yy + 22, g, 23, anchor="end")
        rect(x0 + 115, yy + 4, 300 * r, 22, col, 0.85)
    text(x0 + 115, y + 262, "reads per gene", 23)

finish(Y, "FigureCostModel")
