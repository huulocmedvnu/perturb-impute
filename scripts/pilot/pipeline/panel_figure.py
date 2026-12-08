"""Figure 2: how the panel is chosen, as an SVG schematic exported to PNG (600 dpi) and PDF.
Rows: reference datasets, scoring of the candidates, choice and update, read-cost-weighted panel. Marks are schematic.
Canvas units: 10 per mm, 180 mm wide.
Usage: python3 panel_figure.py [SUMMARY_DIR] OUT_DIR"""
import json, math, os, random, subprocess, sys

F = sys.argv[-1]
_NJ = os.path.join(sys.argv[1], "numbers.json") if len(sys.argv) > 2 else None
_N = json.load(open(_NJ)) if _NJ and os.path.exists(_NJ) else {}
K = str(_N["panel_k"]) if "panel_k" in _N else "K"
W = 1800
INK, GREY, LINE, EMPTY = "#111111", "#8C96A8", "#DCE1EA", "#EEF0F4"
PAL = {"K562": "#636EFA", "RPE1": "#EF553B", "HepG2": "#00CC96", "Jurkat": "#AB63FA", "HCT116": "#FFA15A", "HEK293T": "#19D3F3"}
FONT = "Arial, Helvetica, sans-serif"
# viewBox crop: x from X0, width VW, drawn 180 mm wide; 1 pt = 3.528 units at 1800
X0, VW = 440, 1360
TMIN, TMAX = 22, 31          # 8.2 and 11.6 pt at final size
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


def rect(x, y, w, h, fill, op=1.0, stroke=None, dash=None):
    s = f" stroke='{stroke}' stroke-width='2.5'" if stroke else ""
    d = f" stroke-dasharray='{dash}'" if dash else ""
    add(f"<rect x='{x:.1f}' y='{y:.1f}' width='{w:.1f}' height='{h:.1f}' fill='{fill}' fill-opacity='{op}'{s}{d}/>")


def heat(x, y, n, col, val, s=13, gap=2):
    for r in range(n):
        for c in range(n):
            v = val(r, c)
            rect(x + c * (s + gap), y + r * (s + gap), s, s, col if v is not None else EMPTY, v if v is not None else 1)


def math(x, y, tex, scale=1.0):
    """LaTeX-style formula drawn by mathtext in Arial, embedded as vector paths; (x, y) is the top-left corner"""
    import base64, io, re, matplotlib
    matplotlib.use("svg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
                         "svg.fonttype": "path", "text.color": INK})
    fig = plt.figure(figsize=(0.01, 0.01)); fig.text(0, 0, tex, fontsize=24)
    b = io.StringIO(); fig.savefig(b, format="svg", bbox_inches="tight", pad_inches=0.02, transparent=True); plt.close(fig)
    t = b.getvalue(); w = float(re.search(r'width="([0-9.]+)pt"', t).group(1)); h = float(re.search(r'height="([0-9.]+)pt"', t).group(1))
    k = 1.333 * scale
    add(f"<image x='{x:.1f}' y='{y:.1f}' width='{w * k:.1f}' height='{h * k:.1f}' href='data:image/svg+xml;base64,{base64.b64encode(t.encode()).decode()}'/>")


add("<svg xmlns='http://www.w3.org/2000/svg' width='180mm' height='@HMM@mm' viewBox='@X0@ 0 @VW@ @H@'>")
add(f"<defs><marker id='ah' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='4' markerHeight='4' orient='auto'>"
    f"<path d='M0,0 L10,5 L0,10 Z' fill='{GREY}'/></marker></defs>")
add("<rect width='1800' height='@H@' fill='white'/>")
C1, C2 = 40, 520
RH = [300, 340, 280, 300]
Y = [40]
for h in RH:
    Y.append(Y[-1] + h)


def row_frame(k, col, title, lines_):
    y = Y[k]
    text(C2 - 62, y + 48, title.split()[0], 31, "bold")
    if k:
        line(C2 - 62, y, W - 40, y, LINE, 2)
    return y


NG = 8
random.seed(7)
atl = list(PAL)
SCREEN = "HepG2"

# ---------------------------------------------------------------- a atlases
y = row_frame(0, INK, "a  Reference datasets", ["Perturbation responses (z-scores)", "Reference of the same cell type", "as the test dataset excluded", "(here: test set HepG2)"])
for k, a in enumerate(atl):
    x0 = C2 + k * 205
    col = PAL[a]
    out = a == SCREEN
    text(x0 + 70, y + 44, a, 25, "bold", "middle", fill=GREY if out else col)
    if out:
        rect(x0, y + 62, 140, 140, "none", 1, GREY, "8 6")
        line(x0 + 10, y + 72, x0 + 130, y + 192, GREY, 3); line(x0 + 130, y + 72, x0 + 10, y + 192, GREY, 3)
        text(x0 + 70, y + 236, "excluded", 24, anchor="middle", fill=GREY)
        continue
    rnd = random.Random(k)
    heat(x0 + 5, y + 66, NG, col, lambda r, c: 1.0 if r == c else 0.12 + 0.55 * rnd.random() * (1 if (r + c + k) % 3 else 0.3), s=14, gap=3)
    text(x0 + 70, y + 236, "gene-gene", 23, anchor="middle")
    text(x0 + 70, y + 262, "covariance", 23, anchor="middle")

# ---------------------------------------------------------------- b scoring
y = row_frame(1, "#636EFA", "b  Variance reduction", ["Reduction in the residual", "variance of all genes if the gene", "is added, in each reference", "Scaled by the total variance", "of each reference and summed"])
genes = [f"g{i + 1}" for i in range(NG)]
keep = [a for a in atl if a != SCREEN]
sc = {a: [random.random() ** 1.5 for _ in genes] for a in keep}
for a in keep:
    t = sum(sc[a]); sc[a] = [v / t for v in sc[a]]
tot = [sum(sc[a][i] for a in keep) for i in range(NG)]
best = max(range(NG), key=lambda i: tot[i])
for i in range(NG):                       # keep the chosen gene clearly highest
    if i != best and tot[i] > 0.8 * tot[best]:
        for a in keep:
            sc[a][i] *= 0.75
tot = [sum(sc[a][i] for a in keep) for i in range(NG)]
bx, by, bw, bh = C2 + 20, Y[1] + 280, 70, 180 / max(tot)
for i in range(NG):
    yy = by
    for a in keep:
        h = sc[a][i] * bh
        rect(bx + i * bw, yy - h, bw - 22, h, PAL[a], 0.9)
        yy -= h
    text(bx + i * bw + (bw - 22) / 2, by + 30, genes[i], 23, anchor="middle", weight="bold" if i == best else "normal")
line(bx - 8, by, bx + NG * bw, by, INK, 2.5)
text(bx + best * bw + (bw - 22) / 2, by - tot[best] * bh - 14, "largest", 24, anchor="middle", weight="bold")
text(bx, Y[1] + 30, "summed variance reduction of each candidate gene", 24)
lx = C2 + 620
for j, a in enumerate(keep):
    rect(lx, Y[1] + 90 + j * 36, 22, 22, PAL[a], 0.9); text(lx + 34, Y[1] + 109 + j * 36, a, 24)
fx = lx + 190
# pictorial equation: covariance of the gene with all genes, squared, over its own remaining variance plus noise
B = "#636EFA"
text(fx, Y[1] + 60, "variance reduction of a gene", 24, "bold")
for k, v in enumerate((0.9, 0.35, 0.6, 0.2, 0.75, 0.3, 0.5)):
    rect(fx + 10 + k * 20, Y[1] + 100, 17, 17, B, v)
text(fx + 190, Y[1] + 103, "covariance with", 23)
text(fx + 190, Y[1] + 128, "all other genes", 23)
line(fx, Y[1] + 150, fx + 370, Y[1] + 150, INK, 2.5)
rect(fx + 10, Y[1] + 172, 17, 17, B, 0.9)
text(fx + 36, Y[1] + 188, "+ noise", 23)
text(fx + 190, Y[1] + 180, "variance not yet", 23)
text(fx + 190, Y[1] + 205, "explained by the panel", 23)
text(fx, Y[1] + 262, "in each reference, then summed", 23)


# ---------------------------------------------------------------- c choose and update
y = row_frame(2, "#00CC96", "c  Greedy selection", ["Add the gene with the largest", "summed variance reduction", "Condition the covariance of", "every reference on the panel", f"Repeat until {K} genes"])
x0 = C2 + 10
rnd = random.Random(3)
base = [[1.0 if r == c else 0.15 + 0.55 * rnd.random() for c in range(NG)] for r in range(NG)]
text(x0 + 60, y + 44, "before", 25, "bold", "middle")
heat(x0, y + 62, NG, "#00CC96", lambda r, c: base[r][c], s=14, gap=3)
for d in (best,):
    rect(x0 + d * 17 - 2, y + 60, 18, NG * 17 + 2, "none", 1, INK)
text(x0 + 68, y + 232, f"chosen: {genes[best]}", 24, anchor="middle")
line(x0 + 160, y + 130, x0 + 240, y + 130, GREY, 4, head=True)
x1 = x0 + 270
text(x1 + 60, y + 44, "after", 25, "bold", "middle")
heat(x1, y + 62, NG, "#00CC96", lambda r, c: None if best in (r, c) else max(0.06, base[r][c] - 0.6 * base[r][best] * base[best][c]), s=14, gap=3)
text(x1 + 68, y + 232, "residual covariance", 24, anchor="middle")
# panel strip growing
sx = C2 + 560
text(sx, y + 44, "panel after each step", 25, "bold")
for k in range(5):
    yy = y + 70 + k * 36
    n = k + 1
    for j in range(n):
        rect(sx + j * 26, yy, 22, 22, "#00CC96", 0.9)
    text(sx + 150, yy + 19, ["step 1", "step 2", "step 3", "...", f"step {K}"][k], 24)

# ---------------------------------------------------------------- d read-aware variant
y = row_frame(3, "#FFA15A", "d  Read-cost-weighted panel", ["Cost of a targeted readout", "scales with the reads of the", "panel genes. Variance reduction", "divided by the read share of", "the gene plus a constant"])
ex = [("RPL19", 0.95, 0.9), ("MT-CO1", 0.8, 1.0), ("gene X", 0.6, 0.08), ("gene Y", 0.45, 0.05)]
bx, by = C2 + 30, y + 250
for i, (g, s_, r_) in enumerate(ex):
    x = bx + i * 150
    rect(x, by - s_ * 160, 36, s_ * 160, "#636EFA", 0.85)
    rect(x + 42, by - r_ * 160, 36, r_ * 160, GREY, 0.6)
    text(x + 39, by + 30, g, 23, anchor="middle")
line(bx - 10, by, bx + 4 * 150 - 30, by, INK, 2.5)
rect(bx, y + 30, 22, 22, "#636EFA", 0.85); text(bx + 32, y + 49, "variance reduction", 24)
rect(bx + 280, y + 30, 22, 22, GREY, 0.6); text(bx + 312, y + 49, "share of reads", 24)
line(C2 + 590, y + 190, C2 + 690, y + 190, GREY, 4, head=True)
text(C2 + 640, y + 120, "divided by", 23, anchor="middle")
text(C2 + 640, y + 148, "read share", 23, anchor="middle")
text(C2 + 640, y + 176, "+ constant", 23, anchor="middle")

rx = C2 + 730
pr = [s_ / (r_ + 0.15) for _, s_, r_ in ex]
m = max(pr)
for i, (g, _, _) in enumerate(ex):
    v = pr[i] / m
    rect(rx + i * 110, by - v * 160, 60, v * 160, "#FFA15A", 0.9)
    text(rx + i * 110 + 30, by + 30, g, 23, anchor="middle")
line(rx - 10, by, rx + 4 * 110 - 30, by, INK, 2.5)
text(rx, y + 49, "variance reduction per read", 24, fill=INK)

y_end = Y[-1] + 10
add("</svg>")
Hf = y_end + 10
out = "\n".join(svg).replace("@HMM@", f"{Hf / VW * 180:.1f}").replace("@X0@", str(X0)).replace("@VW@", str(VW)).replace("@H@", str(Hf))
os.makedirs(F, exist_ok=True)
p = os.path.join(F, "FigurePanel.svg")
open(p, "w").write(out + "\n")
subprocess.run(["rsvg-convert", "-w", str(round(180 / 25.4 * 600)), "-b", "white", "-o", os.path.join(F, "FigurePanel.png"), p], check=True)
subprocess.run(["rsvg-convert", "-f", "pdf", "-o", os.path.join(F, "FigurePanel.pdf"), p], check=True)
print("wrote", p)
