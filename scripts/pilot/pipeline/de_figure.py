"""Differential expression figure (FigureDE), 100 pilot perturbations per test dataset.
a, recall of the DE genes of the held-out half. b, opposite-sign calls among calls with |z| > 3 in the held-out half,
with the same rate between the two measured halves as crosses. Both on a log scale, a zero rate on a separate stub.
Reads SUMMARY_DIR/de.tsv. Writes FigureDE.png (600 dpi) and FigureDE.pdf.
Usage: python3 de_figure.py SUMMARY_DIR OUT_DIR"""
import math, sys
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from result_style import METHODS, DATASETS, BLACK, GREY, LIGHT, FONT, rd, layout, letter, save

SDIR, OUT = sys.argv[1], sys.argv[2]
KEYS = ["knn", "sparse", "atlas_only", "softimpute", "method"]   # drawing order, the design last (on top)
FLOOR = "replicate_floor"


def num(v):
    try:
        x = float(v)
        return None if math.isnan(x) else x
    except (TypeError, ValueError):
        return None


rows = rd(SDIR, "de.tsv")
tab = {}
for r in rows:
    tab.setdefault(r["measure"], {})[r["screen"]] = {k: num(r.get(k)) for k in KEYS + [FLOOR]}
keys = [k for k in KEYS if any(k in r and num(r[k]) is not None for r in rows)]

# test datasets in the order of DATASETS, grouped; unknown datasets last
present = list(dict.fromkeys(r["screen"] for r in rows))
order = [d for d in DATASETS if d in present] + [d for d in present if d not in DATASETS]
group = lambda d: DATASETS[d][1] if d in DATASETS else "Other"
label = lambda d: DATASETS[d][0] if d in DATASETS else d
GAP = 0.9                                   # extra space between groups, in rows
ypos, groups, y = {}, [], 0.75
for i, d in enumerate(order):
    if i and group(d) != group(order[i - 1]):
        y += GAP
    if not groups or groups[-1][0] != group(d):
        groups.append((group(d), y))
    ypos[d] = y
    y += 1
ymax = y - 1
DODGE = {k: (j - (len(keys) - 1) / 2) * 0.11 for j, k in enumerate(keys)}   # vertical offset of each method within a row

# columns: a (log), spacer, b zero stub, b (log)
has_zero_b = any(v == 0 for d in tab.get("de_conf_opp", {}).values() for v in d.values() if v is not None)
W_A, W_SP, W_Z = 0.44, 0.08, 0.045 if has_zero_b else 0.0
W_B = 1 - W_A - W_SP - W_Z
fig = make_subplots(1, 4, column_widths=[W_A, W_SP, max(W_Z, 1e-3), W_B], horizontal_spacing=0, shared_yaxes=True)


def logrange(vals, pad=0.12):
    v = [x for x in vals if x is not None and x > 0]
    lo, hi = math.log10(min(v)), math.log10(max(v))
    span = hi - lo
    return [lo - pad * span, hi + pad * span]


def logticks(rng):
    out = []
    for e in range(math.floor(rng[0]), math.ceil(rng[1]) + 1):
        for m in (1, 3) if rng[1] - rng[0] < 2.6 else (1,):
            t = m * 10 ** e
            if rng[0] <= math.log10(t) <= rng[1]:
                out.append(t)
    txt = [("%g" % t) for t in out]
    return out, txt


def mk(k):
    lab, col, sym = METHODS[k]
    filled = not sym.endswith("open") and sym not in ("x", "cross")
    return dict(color=col, symbol=sym, size=7.5 if k == "method" else 6.5, line=dict(color=col, width=1.6 if not filled else 0.6))


def panel(measure, col_log, col_zero):
    data = tab.get(measure, {})
    vals = [data[d][k] for d in order if d in data for k in keys]
    floors = [data[d][FLOOR] for d in order if d in data] if col_zero else []
    rng = logrange([100 * v for v in vals + floors if v is not None])
    for k in keys:
        lab, colr, _ = METHODS[k]
        pts = [(100 * data[d][k], ypos[d] + DODGE[k]) for d in order if d in data and data[d][k] is not None]
        pos = [p for p in pts if p[0] > 0]
        zer = [p for p in pts if p[0] <= 0]
        fig.add_trace(go.Scatter(x=[p[0] for p in pos], y=[p[1] for p in pos], mode="markers", name=lab, legendgroup=k,
                                 showlegend=measure == "de_recall", marker=mk(k), cliponaxis=False), 1, col_log)
        if zer and col_zero:
            fig.add_trace(go.Scatter(x=[0] * len(zer), y=[p[1] for p in zer], mode="markers", legendgroup=k, showlegend=False,
                                     marker=mk(k), cliponaxis=False), 1, col_zero)
    if col_zero:
        lab, colr, sym = METHODS["replicate"]
        fl = [(100 * data[d][FLOOR], ypos[d]) for d in order if d in data and data[d][FLOOR] is not None]
        style = dict(color=colr, symbol=sym, size=6.5, line=dict(color=colr, width=0.4))
        fig.add_trace(go.Scatter(x=[p[0] for p in fl if p[0] > 0], y=[p[1] for p in fl if p[0] > 0], mode="markers", name=lab,
                                 legendgroup="replicate", marker=style, cliponaxis=False), 1, col_log)
        fig.add_trace(go.Scatter(x=[0 for p in fl if p[0] <= 0], y=[p[1] for p in fl if p[0] <= 0], mode="markers",
                                 legendgroup="replicate", showlegend=False, marker=style, cliponaxis=False), 1, col_zero)
    tv, tt = logticks(rng)
    fig.update_xaxes(type="log", range=rng, tickvals=tv, ticktext=tt, row=1, col=col_log)
    return rng


panel("de_recall", 1, None)
panel("de_conf_opp", 4, 3 if has_zero_b else None)

H_MM = 30 + 7.0 * (ymax + 1.0)
layout(fig, 180, H_MM, l=112, r=14, t=18, b=112)
yr = [ymax + 0.6, -0.15]
fig.update_yaxes(range=yr, tickvals=[ypos[d] for d in order], ticktext=[label(d) for d in order], ticks="", showline=False, row=1, col=1)
for c in (2, 3, 4):
    fig.update_yaxes(range=yr, showticklabels=False, ticks="", showline=False, row=1, col=c)
fig.update_xaxes(visible=False, row=1, col=2)
if has_zero_b:
    fig.update_xaxes(range=[-1, 1], tickvals=[0], ticktext=["0"], row=1, col=3)
else:
    fig.update_xaxes(visible=False, row=1, col=3)
def xtitle(text, x0, x1):
    fig.add_annotation(text=text, xref="paper", yref="paper", x=(x0 + x1) / 2, y=0, yshift=-27, xanchor="center", yanchor="top",
                       showarrow=False, font=dict(family=FONT, size=12, color=BLACK))


dA = fig.layout.xaxis.domain
xtitle("Recall of DE genes of replicate B (%)", *dA)
d4 = fig.layout.xaxis4.domain
if has_zero_b:
    d3 = fig.layout.xaxis3.domain
    xtitle("Sign discordance among calls with |z| > 3 (%)", d3[0], d4[1])
    # axis break marks between the zero stub and the log axis
    xb = d3[1] + (d4[0] - d3[1]) / 2
    for dx in (-0.006, 0.006):
        fig.add_shape(type="line", xref="paper", yref="paper", x0=xb + dx - 0.004, x1=xb + dx + 0.004, y0=-0.012, y1=0.012,
                      line=dict(color=BLACK, width=1))
    fig.update_xaxes(domain=[d3[0], d3[1] - 0.004], row=1, col=3)
    fig.update_xaxes(domain=[d4[0] + 0.012, d4[1]], row=1, col=4)
    dB = d3
else:
    xtitle("Sign discordance among calls with |z| > 3 (%)", *d4)
    dB = d4

# group labels in the tick label column
for gname, gy in groups:
    fig.add_annotation(text=f"<b>{gname}</b>", xref="paper", yref="y", x=0, y=gy - 0.62, xshift=-108, xanchor="left", yanchor="middle",
                       showarrow=False, font=dict(family=FONT, size=11, color=BLACK))

H_PX = fig.layout.height - fig.layout.margin.t - fig.layout.margin.b
fig.update_layout(legend=dict(orientation="h", x=-106 / (fig.layout.width - 126), xanchor="left", y=-58 / H_PX, yanchor="top", entrywidthmode="pixels",
                              entrywidth=205, traceorder="normal", itemsizing="trace", tracegroupgap=0))
letter(fig, "a", -112 / (fig.layout.width - 112 - 14), 1.0)
letter(fig, "b", dB[0] - 0.03, 1.0)
save(fig, OUT, "FigureDE")
