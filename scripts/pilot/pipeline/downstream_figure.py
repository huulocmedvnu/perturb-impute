"""Downstream analyses figure (FigureDownstream), 100 calibration perturbations per test dataset, mean over splits.
a, AUROC of same-complex pairs (CORUM) from pairwise profile correlation, with replicate B and permuted complex labels.
b, c, precision of gene set calls (Hallmark, GO biological process) at the number of calls of replicate B.
d, median Spearman correlation with replicate B of the response of the 500 most variable genes across test perturbations.
Reads SUMMARY_DIR/downstream.tsv. Writes FigureDownstream.png (600 dpi) and FigureDownstream.pdf.
Usage: python3 downstream_figure.py SUMMARY_DIR OUT_DIR"""
import math, os, sys
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from result_style import METHODS, DATASETS, BLACK, GREY, FONT, rd, layout, letter, save

SDIR, OUT = sys.argv[1], sys.argv[2]
if not os.path.exists(os.path.join(SDIR, "downstream.tsv")):
    sys.exit(0)
KIND = {"repA": "replicate", "mc": "softimpute", "ref": "atlas_only", "method": "method"}   # drawing order, the method last
PANELS = [("complexes", "auroc", "AUROC of<br>same-complex pairs"),
          ("enrichment_hallmark", "precision_matched", "Precision of<br>Hallmark gene sets"),
          ("enrichment_gobp", "precision_matched", "Precision of GO<br>biological process sets"),
          ("regulators", "spearman_top500", "Spearman correlation,<br>500 most variable genes")]


def num(v):
    try:
        x = float(v)
        return None if math.isnan(x) else x
    except (TypeError, ValueError):
        return None


rows = rd(SDIR, "downstream.tsv")
tab = {}
for r in rows:
    tab[(r["screen"], r["analysis"], r["measure"])] = r
present = list(dict.fromkeys(r["screen"] for r in rows if r["screen"] in DATASETS and (r["analysis"], r["measure"]) in {(a, m) for a, m, _ in PANELS}))
order = [d for d in DATASETS if d in present]
group = lambda d: DATASETS[d][1]
ypos, groups, y = {}, [], 0.75
for i, d in enumerate(order):
    if i and group(d) != group(order[i - 1]):
        y += 0.9
    if not groups or groups[-1][0] != group(d):
        groups.append((group(d), y))
    ypos[d] = y
    y += 1
ymax = y - 1
DODGE = {k: (j - 1.5) * 0.12 for j, k in enumerate(KIND)}

fig = make_subplots(1, 4, shared_yaxes=True, horizontal_spacing=0.035)


def mk(key, size=6.5):
    lab, col, sym = METHODS[key]
    filled = not sym.endswith("open") and sym not in ("x", "cross")
    return dict(color=col, symbol=sym, size=7.5 if key == "method" else size, line=dict(color=col, width=0.6 if filled else 1.6))


for c, (an, me, title) in enumerate(PANELS, 1):
    for kind, key in KIND.items():
        pts = [(num(tab[(d, an, me)][kind]), ypos[d] + DODGE[kind]) for d in order if (d, an, me) in tab]
        pts = [p for p in pts if p[0] is not None]
        lab = METHODS[key][0] if key != "replicate" else "Replicate A"
        fig.add_trace(go.Scatter(x=[p[0] for p in pts], y=[p[1] for p in pts], mode="markers", name=lab, legendgroup=key,
                                 showlegend=c == 1, marker=mk(key), cliponaxis=False), 1, c)
    if an == "complexes":
        for col, nm, sym in (("replicate_B", "Replicate B", "line-ns-open"), ("permuted", "Permuted complex labels", "line-ns-open")):
            pts = [(num(tab[(d, an, me)][col]), ypos[d]) for d in order if (d, an, me) in tab]
            pts = [p for p in pts if p[0] is not None]
            colr = BLACK if col == "replicate_B" else GREY
            fig.add_trace(go.Scatter(x=[p[0] for p in pts], y=[p[1] for p in pts], mode="markers", name=nm,
                                     marker=dict(color=colr, symbol=sym, size=11, line=dict(color=colr, width=1.8)), cliponaxis=False), 1, c)
    fig.add_annotation(text=title, xref=f"x{c if c > 1 else ''} domain", yref="paper", x=0.5, y=0, yshift=-27, xanchor="center",
                       yanchor="top", showarrow=False, font=dict(family=FONT, size=11, color=BLACK))

H_MM = 30 + 7.0 * (ymax + 1.0)
layout(fig, 180, H_MM, l=112, r=10, t=18, b=118)
yr = [ymax + 0.6, -0.15]
fig.update_yaxes(range=yr, tickvals=[ypos[d] for d in order], ticktext=[DATASETS[d][0] for d in order], ticks="", showline=False, row=1, col=1)
for c in (2, 3, 4):
    fig.update_yaxes(range=yr, showticklabels=False, ticks="", showline=False, row=1, col=c)
fig.update_xaxes(range=[0.35, 1.0], row=1, col=1)
for gname, gy in groups:
    fig.add_annotation(text=f"<b>{gname}</b>", xref="paper", yref="y", x=0, y=gy - 0.62, xshift=-108, xanchor="left", yanchor="middle",
                       showarrow=False, font=dict(family=FONT, size=11, color=BLACK))
H_PX = fig.layout.height - fig.layout.margin.t - fig.layout.margin.b
fig.update_layout(legend=dict(orientation="h", x=-106 / (fig.layout.width - 122), xanchor="left", y=-66 / H_PX, yanchor="top",
                              entrywidthmode="pixels", entrywidth=215, traceorder="normal", itemsizing="trace", tracegroupgap=0))
for c, l in enumerate("abcd", 1):
    dom = getattr(fig.layout, f"xaxis{c if c > 1 else ''}").domain
    letter(fig, l, dom[0] - (112 / (fig.layout.width - 122) if c == 1 else 0.02), 1.0)
save(fig, OUT, "FigureDownstream")
