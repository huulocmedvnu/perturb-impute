"""Accuracy figure (FigureAccuracy): replicate-normalised correlation of each method in the test datasets.
a, annotated tiles, test datasets as rows and methods as columns, darker is higher. The further test datasets of
   screens_ext.tsv form the last group, with their calibration set size (100 or 50) in parentheses.
b, the 13 test datasets by method, one point per test dataset, median as a black bar, dashed line at 1.
Methods without a calibration set: k-nearest-neighbour regression, orthogonal matching pursuit, reference covariance
alone. With 100 calibration perturbations: matrix completion and CalPanel.
Usage: python3 accuracy_figure.py SUMMARY_DIR OUT_DIR"""
import math, statistics, sys
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from result_style import METHODS, DATASETS, BLACK, FONT, rd, layout, letter, save, axes
from tiles import panel, rows_of, clean, GOOD

SDIR, OUT = sys.argv[1], sys.argv[2]
COLS = [("knn", "knn"), ("sparse", "sparse"), ("atlas_only", "atlas_only"), ("softimpute_100", "softimpute"), ("method_100", "method")]
NO_PILOT, PILOT = COLS[:3], COLS[3:]


def num(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) else v


main = [r for r in rd(SDIR, "screens.tsv") if r["screen"] in DATASETS]
val = {(r["screen"], m): num(r.get(c)) for r in main for c, m in COLS}
EXTL = {"K562_UPR": "K562 UPR", "neuron_CRISPRi": "Neurons CRISPRi", "neuron_CRISPRa": "Neurons CRISPRa"}
EXTC = {"knn": "knn", "sparse": "sparse", "atlas_only": "atlas_only", "softimpute": "softimpute", "method": "method"}
labels = {}
try:
    ext = [r for r in rd(SDIR, "screens_ext.tsv") if r["screen"] in EXTL]
except FileNotFoundError:
    ext = []
for r in ext:
    labels[r["screen"]] = f"{EXTL[r['screen']]} ({r['n_calibration']})"
    for _, m in COLS:
        val[(r["screen"], m)] = num(r.get(EXTC[m]))
order = rows_of([r["screen"] for r in main] + [r["screen"] for r in ext])

fig = make_subplots(1, 2, column_widths=[5.2, 4.8], horizontal_spacing=0.20)
panel(fig, 1, order, [m for _, m in COLS], lambda d, m: val.get((d, m)), GOOD, kind="num", labels=labels,
      title="Replicate-normalised correlation")

# b: one row per method in two blocks, one point per test dataset
y, yb, heads = 0, {}, []
for name, block in (("No calibration set", NO_PILOT), ("100 calibration perturbations", PILOT)):
    heads.append((name, y)); y += 1
    for _, m in block:
        yb[m] = y; y += 1
NB = y
for k, (_, m) in enumerate(COLS):
    lab, col, sym = METHODS[m]
    vs = [(val[(r["screen"], m)], i) for i, r in enumerate(main) if val[(r["screen"], m)] is not None]
    off = [((i % 5) - 2) * 0.11 for _, i in vs]
    fig.add_trace(go.Scatter(x=[v for v, _ in vs], y=[yb[m] + o for o in off], mode="markers", showlegend=False,
                             marker=dict(symbol=sym, size=7 if not sym.endswith("open") else 6.5, color=col, opacity=0.85,
                                         line=dict(color=col, width=1.4))), 1, 2)
    med = statistics.median(v for v, _ in vs)
    fig.add_shape(type="line", x0=med, x1=med, y0=yb[m] - 0.38, y1=yb[m] + 0.38, xref="x2", yref="y2", line=dict(color=BLACK, width=2.5))
fig.add_shape(type="line", x0=1, x1=1, y0=0, y1=1, xref="x2", yref="y2 domain", line=dict(color=BLACK, width=1, dash="dash"))
SHORTB = {"knn": "k-NN", "sparse": "OMP", "atlas_only": "Reference covariance", "softimpute": "Matrix completion", "method": "<b>CalPanel</b>"}

H_MM = 26 + 5.4 * len(order)
layout(fig, 180, H_MM, l=118, r=8, t=34, b=40)
clean(fig)
fig.update_xaxes(showline=True, linecolor=BLACK, ticks="outside", tickcolor=BLACK, side="bottom", title="Replicate-normalised correlation",
                 title_font=dict(family=FONT, size=11, color=BLACK), tickfont=dict(family=FONT, size=10, color=BLACK), row=1, col=2)
fig.update_yaxes(range=[NB - 0.4, -0.6], tickvals=list(yb.values()), ticktext=[SHORTB[m] for m in yb], row=1, col=2,
                 tickfont=dict(family=FONT, size=10.5, color=BLACK), domain=[0.25, 1.0])
for name, p in heads:
    fig.add_annotation(text=f"<b>{name}</b>", xref="x2 domain", yref="y2", x=0, y=p, xshift=2, xanchor="left", yanchor="middle",
                       showarrow=False, font=dict(family=FONT, size=10.5, color=BLACK))
W = fig.layout.width - 126
letter(fig, "a", -118 / W, 1.0)
letter(fig, "b", fig.layout.xaxis2.domain[0] - 0.19, 1.0)
for l in "ab":
    fig.update_annotations(selector=dict(text=f"<b>{l}</b>"), yshift=16)
save(fig, OUT, "FigureAccuracy")
