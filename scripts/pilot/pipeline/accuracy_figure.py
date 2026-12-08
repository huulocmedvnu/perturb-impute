"""Accuracy figure: accuracy of each method in the test datasets, relative to a second measurement.
a: one row per test dataset, grouped by dataset type, one marker per method, dashed line at 1.
b: one row per method, one marker per test dataset, median as a black bar.
Methods without a pilot: nearest reference perturbations, sparse reference combination, average reference.
Methods with 100 pilot perturbations: matrix completion and the design.
All ranges, orders and positions are computed from screens.tsv.
Usage: python3 accuracy_figure.py SUMMARY_DIR OUT_DIR"""
import math, statistics, sys
import plotly.graph_objects as go
from result_style import METHODS, DATASETS, BLACK, GREY, LIGHT, FONT, rd, layout, letter, save

SDIR, OUT = sys.argv[1], sys.argv[2]
# (column in screens.tsv, key in METHODS)
COLS = [("knn", "knn"), ("sparse", "sparse"), ("atlas_only", "atlas_only"),
        ("softimpute_100", "softimpute"), ("method_100", "method")]
NO_PILOT, PILOT = COLS[:3], COLS[3:]


def num(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) else v


rows = [r for r in rd(SDIR, "screens.tsv") if r["screen"] in DATASETS]
order = {k: i for i, k in enumerate(DATASETS)}
rows.sort(key=lambda r: order[r["screen"]])
groups = []
for r in rows:
    g = DATASETS[r["screen"]][1]
    if not groups or groups[-1][0] != g:
        groups.append((g, []))
    groups[-1][1].append(r)
val = {(r["screen"], c): num(r.get(c)) for r in rows for c, _ in COLS}
allv = [v for v in val.values() if v is not None] + [1.0]

# shared x range from the data, ticks at a step that gives 3 to 6 ticks
xmax = max(allv) * 1.05
step = next(s for s in (0.1, 0.2, 0.25, 0.5, 1.0, 2.0) if xmax / s <= 5)
XR = [0, xmax]
TICKS = [round(i * step, 6) for i in range(int(math.floor(xmax / step + 1e-9)) + 1)]


def wrap(s, n=18):
    """Break a label into two lines near the middle when longer than n characters."""
    if len(s) <= n or " " not in s:
        return s
    cuts = [i for i, ch in enumerate(s) if ch == " "]
    i = min(cuts, key=lambda c: abs(c - len(s) / 2))
    return s[:i] + "<br>" + s[i + 1:]


# panel geometry in paper coordinates
AX0, AX1 = 0.165, 0.555          # panel a
BX0, BX1 = 0.775, 1.0            # panel b
fig = go.Figure()
fig.update_layout(xaxis=dict(domain=[AX0, AX1], range=XR, tickvals=TICKS, title="Replicate-normalised correlation"),
                  yaxis=dict(domain=[0, 0.80], anchor="x"),
                  xaxis2=dict(domain=[BX0, BX1], range=XR, tickvals=TICKS, title="Replicate-normalised correlation", anchor="y2"),
                  yaxis2=dict(domain=[0, 0.80], anchor="x2"))

# a: dataset rows, a gap row before each group for its label
y, ya, ylab, gpos = 0, {}, [], []
for g, rs in groups:
    gpos.append((g, y))
    y += 1
    for r in rs:
        ya[r["screen"]] = y
        ylab.append((y, DATASETS[r["screen"]][0]))
        y += 1
NA = y
for r in rows:
    vs = [val[(r["screen"], c)] for c, _ in COLS if val[(r["screen"], c)] is not None]
    yy = ya[r["screen"]]
    fig.add_trace(go.Scatter(x=[min(vs), max(vs)], y=[yy, yy], mode="lines", line=dict(color=LIGHT, width=4),
                             hoverinfo="skip", showlegend=False, xaxis="x", yaxis="y"))
for c, m in COLS:
    lab, col, sym = METHODS[m]
    xs = [val[(r["screen"], c)] for r in rows]
    ys = [ya[r["screen"]] for r in rows]
    solid = not sym.endswith("open")
    fig.add_trace(go.Scatter(x=xs, y=ys, mode="markers", name=lab, xaxis="x", yaxis="y", showlegend=False,
                             marker=dict(symbol=sym, size=8 if solid else 7.5, color=col,
                                         line=dict(color=col, width=1.6))))
fig.update_yaxes(selector=dict(anchor="x"), range=[NA - 0.4, -0.6], tickvals=[p for p, _ in ylab],
                 ticktext=[t for _, t in ylab], showline=False, ticks="")
fig.update_layout(yaxis=dict(range=[NA - 0.4, -0.6], tickvals=[p for p, _ in ylab], ticktext=[t for _, t in ylab]))
for g, p in gpos:
    fig.add_annotation(text=f"<b>{g}</b>", x=0.0, xref="paper", y=p, yref="y", xanchor="left", yanchor="middle",
                       showarrow=False, font=dict(family=FONT, size=11, color=BLACK))

# b: method rows, no pilot block then pilot block, gap row between blocks
y, yb, gb = 0, {}, []
for name, block in (("No calibration set", NO_PILOT), ("100 calibration perturbations", PILOT)):
    gb.append((name, y))
    y += 1
    for c, m in block:
        yb[c] = y
        y += 1
NB = y
n = len(rows)
for c, m in COLS:
    lab, col, sym = METHODS[m]
    vs = [(val[(r["screen"], c)], i) for i, r in enumerate(rows) if val[(r["screen"], c)] is not None]
    # deterministic vertical spread so that close values stay visible
    off = [((i % 5) - 2) * 0.11 for _, i in vs]
    solid = not sym.endswith("open")
    fig.add_trace(go.Scatter(x=[v for v, _ in vs], y=[yb[c] + o for o in off], mode="markers", xaxis="x2", yaxis="y2",
                             showlegend=False, marker=dict(symbol=sym, size=7 if solid else 6.5, color=col, opacity=0.85,
                                                           line=dict(color=col, width=1.4))))
    med = statistics.median(v for v, _ in vs)
    fig.add_shape(type="line", x0=med, x1=med, y0=yb[c] - 0.38, y1=yb[c] + 0.38, xref="x2", yref="y2",
                  line=dict(color=BLACK, width=2.5))
fig.update_layout(yaxis2=dict(range=[NB - 0.4, -0.6], tickvals=list(yb.values()),
                              ticktext=[wrap(METHODS[m][0]) for c, m in COLS], showline=False, ticks=""))
for name, p in gb:
    fig.add_annotation(text=f"<b>{name}</b>", x=AX1 + 0.075, xref="paper", y=p, yref="y2", xanchor="left",
                       yanchor="middle", showarrow=False, font=dict(family=FONT, size=11, color=BLACK))

# second measurement: dashed line at 1 in both panels
for xr, yr, top in (("x", "y", -0.6), ("x2", "y2", -0.6)):
    fig.add_shape(type="line", x0=1, x1=1, y0=0, y1=1, xref=xr, yref=yr + " domain",
                  line=dict(color=BLACK, width=1, dash="dash"))

# legend for panel a: one entry per method, horizontal above the panels
for c, m in COLS:
    lab, col, sym = METHODS[m]
    solid = not sym.endswith("open")
    fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=lab, xaxis="x", yaxis="y",
                             marker=dict(symbol=sym, size=8, color=col, line=dict(color=col, width=1.6))))
fig.add_trace(go.Scatter(x=[None], y=[None], mode="lines", name=METHODS["replicate"][0], xaxis="x", yaxis="y",
                         line=dict(color=BLACK, width=1.2, dash="dash")))

layout(fig, w_mm=180, h_mm=125, l=8, r=14, t=6, b=36)
fig.update_layout(legend=dict(orientation="h", x=0.0, xanchor="left", y=1.0, yanchor="top", entrywidth=0.5,
                              entrywidthmode="fraction", tracegroupgap=0, itemsizing="trace",
                              font=dict(family=FONT, size=11, color=BLACK)))
fig.update_xaxes(title_standoff=4)
fig.update_yaxes(showline=False, ticks="", tickfont=dict(size=11))
letter(fig, "a", 0.0, 0.81)
letter(fig, "b", AX1 + 0.075, 0.81)
save(fig, OUT, "FigureAccuracy")
