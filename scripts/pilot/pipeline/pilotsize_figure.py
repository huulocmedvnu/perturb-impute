"""FigurePilotSize: accuracy by pilot size, and selected against random pilot perturbations per test dataset.
(a) median ratio over test datasets by pilot size for the design, random pilots and matrix completion, single test datasets thin.
(b) responders among 100 selected and 100 random pilot perturbations, by test dataset.
(c) ratio with 100 selected and 100 random pilot perturbations, by test dataset, in the row order of b.
Usage: python3 pilotsize_figure.py SUMMARY_DIR OUT_DIR"""
import math, os, statistics, sys
import plotly.graph_objects as go
from plotly.subplots import make_subplots

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from result_style import METHODS, DATASETS, BLACK, GREY, LIGHT, REF, FONT, rd, layout, letter, save

S, F = sys.argv[1], sys.argv[2]
rows = rd(S, "screens.tsv")


def val(r, k):
    try:
        v = float(r.get(k, "nan"))
    except ValueError:
        return None
    return None if math.isnan(v) else v


def sizes(prefix):
    """pilot sizes present as columns for a method prefix, ascending"""
    out = []
    for k in rows[0]:
        if k.startswith(prefix + "_") and k[len(prefix) + 1:].isdigit():
            out.append(int(k[len(prefix) + 1:]))
    return sorted(out)


def median(prefix, n):
    v = [val(r, f"{prefix}_{n}") for r in rows]
    v = [x for x in v if x is not None]
    return statistics.median(v) if v else None


def rgba(hexcol, a):
    h = hexcol.lstrip("#")
    return f"rgba({int(h[0:2], 16)},{int(h[2:4], 16)},{int(h[4:6], 16)},{a})"


def label(s):
    return DATASETS.get(s, (s,))[0]


LINES = [("method", 2.4, 7), ("random", 2.0, 7), ("softimpute", 2.0, 7)]
NS = sorted(set(n for p, _, _ in LINES for n in sizes(p)))
D = METHODS["method"][1]

fig = make_subplots(1, 3, column_widths=[0.44, 0.28, 0.28], horizontal_spacing=0.0)
# manual domains: a, gap for b's row labels, b, c
fig.update_layout(xaxis=dict(domain=[0.0, 0.40]), xaxis2=dict(domain=[0.565, 0.775]), xaxis3=dict(domain=[0.80, 1.0]))

# ------------------------------------------------------------------ a
allv = []
for i, r in enumerate(rows):
    pts = [(n, val(r, f"method_{n}")) for n in sizes("method")]
    pts = [p for p in pts if p[1] is not None]
    allv += [p[1] for p in pts]
    fig.add_trace(go.Scatter(x=[p[0] for p in pts], y=[p[1] for p in pts], mode="lines", line=dict(color=rgba(D, 0.28), width=1),
                             name="Single test datasets", legendgroup="single", showlegend=i == 0, hoverinfo="skip"), 1, 1)
for p, w, ms in LINES:
    lab, col, sym = METHODS[p]
    pts = [(n, median(p, n)) for n in sizes(p)]
    pts = [q for q in pts if q[1] is not None]
    allv += [q[1] for q in pts]
    fig.add_trace(go.Scatter(x=[q[0] for q in pts], y=[q[1] for q in pts], mode="lines+markers", name=lab, legendgroup=p,
                             line=dict(color=col, width=w),
                             marker=dict(color=col if not sym.endswith("open") else "white", size=ms, symbol=sym.replace("-open", ""),
                                         line=dict(color=col, width=2))), 1, 1)
for r in rows:
    allv += [v for k in ("softimpute",) for n in sizes(k) for v in [val(r, f"{k}_{n}")] if v is not None]
ylo = 0.0
yhi = math.ceil(max(allv + [1.0]) * 10 + 0.5) / 10
fig.add_trace(go.Scatter(x=[NS[0] / 1.15, NS[-1] * 1.15], y=[1, 1], mode="lines", line=dict(color=REF, width=1, dash="dash"),
                         name=METHODS["replicate"][0], legendgroup="rep", hoverinfo="skip"), 1, 1)
fig.update_xaxes(type="log", tickvals=NS, ticktext=[str(n) for n in NS], range=[math.log10(NS[0] / 1.2), math.log10(NS[-1] * 1.2)],
                 title="Calibration set size", row=1, col=1)
fig.update_yaxes(range=[ylo, yhi], dtick=0.25 if yhi <= 1.5 else 0.5, tickformat=".1f" if yhi > 1.5 else ".2f", title="Replicate-normalised correlation", row=1, col=1)

# ------------------------------------------------------------------ b and c
sel, rnd = "pilot_responders_100", "random_pilot_responders_100"
keep = [r for r in rows if val(r, sel) is not None and val(r, rnd) is not None]
keep.sort(key=lambda r: (val(r, rnd), val(r, sel)), reverse=True)  # top: most responders among random pilots
ylab = [label(r["screen"]) for r in keep]
pos = list(range(len(keep)))[::-1]
RC, SC = METHODS["random"][1], D


def dumbbell(col, ka, kb, showlegend=False):
    xs, ys = [], []
    for r, y in zip(keep, pos):
        a, b = val(r, ka), val(r, kb)
        if a is None or b is None:
            continue
        xs += [a, b, None]; ys += [y, y, None]
    fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color=LIGHT, width=3), showlegend=False, hoverinfo="skip"), 1, col)
    for k, c, filled, name, grp in ((kb, SC, True, METHODS["method"][0], "method"), (ka, RC, False, METHODS["random"][0], "random")):
        pts = [(val(r, k), y) for r, y in zip(keep, pos) if val(r, k) is not None]
        fig.add_trace(go.Scatter(x=[p[0] for p in pts], y=[p[1] for p in pts], mode="markers", name=name, legendgroup=grp, showlegend=False,
                                 marker=dict(color=c, size=8, symbol="circle" if filled else "circle-open", line=dict(color=c, width=2))), 1, col)


dumbbell(2, rnd, sel)
fig.update_xaxes(range=[-4, 104], tickvals=[0, 25, 50, 75, 100], title="Reproducible perturbations<br>among 100 calibration<br>perturbations", row=1, col=2)

dumbbell(3, "random_100", "method_100")
cv = [v for r in keep for v in (val(r, "random_100"), val(r, "method_100")) if v is not None]
clo = math.floor(min(cv + [1.0]) * 4) / 4
chi = math.ceil(max(cv + [1.0]) * 4) / 4
pad = (chi - clo) * 0.04
fig.add_trace(go.Scatter(x=[1, 1], y=[-0.6, len(keep) - 0.4], mode="lines", line=dict(color=REF, width=1, dash="dash"),
                         showlegend=False, hoverinfo="skip"), 1, 3)
fig.update_xaxes(range=[clo - pad, chi + pad], dtick=0.5, tickformat=".1f", title="Replicate-normalised<br>correlation, 100<br>calibration perturbations", row=1, col=3)

for c in (2, 3):
    fig.update_yaxes(range=[-0.6, len(keep) - 0.4], tickvals=pos, ticktext=ylab if c == 2 else None, showticklabels=c == 2,
                     ticks="outside" if c == 2 else "", row=1, col=c)

layout(fig, 180, 100, l=48, r=12, t=44, b=62)
fig.update_yaxes(tickfont=dict(size=11), row=1, col=2)
fig.update_layout(legend=dict(orientation="h", x=0.5, xanchor="center", y=0.995, yanchor="top", yref="container",
                              font=dict(size=11), itemwidth=30, traceorder="grouped", tracegroupgap=0))
fig.update_xaxes(title_standoff=6)
# legend order: medians first, then single test datasets and the reference line
for t in fig.data:
    t.legendrank = {"method": 1, "random": 2, "softimpute": 3, "single": 4, "rep": 5}.get(t.legendgroup, 9)
letter(fig, "a", -0.075, 1.0)
letter(fig, "b", 0.44, 1.0)
letter(fig, "c", 0.785, 1.0)
save(fig, F, "FigurePilotSize")
