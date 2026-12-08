"""Patient cohort figure (FigurePatients).
a, ratio by the number of fully sequenced profiles in the Luoma cohort and in the FELINE cohort, mean over the splits.
Methods without a pilot are drawn at zero. b, opposite-sign calls among confident calls in the Luoma cohort.
Reads SUMMARY_DIR/patients.tsv. Writes FigurePatients.png (600 dpi) and FigurePatients.pdf.
Usage: python3 patients_figure.py SUMMARY_DIR OUT_DIR"""
import math, sys
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from result_style import METHODS, DATASETS, BLACK, FONT, rd, layout, letter, save

SDIR, OUT = sys.argv[1], sys.argv[2]
# (model, selection) in patients.tsv -> method key of result_style
MAP = {("knn_atlas", "none"): "knn", ("sparse_atlas", "none"): "sparse",
       ("atlas_nopilot", "none"): "atlas_only", ("softimpute", "panel_strength"): "softimpute",
       ("multi", "random"): "random", ("multi", "panel_strength"): "method"}
NOPILOT = ["knn", "sparse", "atlas_only"]
PILOT = ["softimpute", "random", "method"]                  # drawing order, the design last (on top)
COHORT = {"luoma": "Luoma", "feline": "FELINE"}


def num(v):
    try:
        x = float(v)
        return None if math.isnan(x) else x
    except (TypeError, ValueError):
        return None


val = {}                                                    # (cohort, key, n) -> row
for r in rd(SDIR, "patients.tsv"):
    k = MAP.get((r["model"], r["selection"]))
    n = int(float(r["n_pilot"]))
    if k is None or (k in NOPILOT) != (n == 0):
        continue
    val[(r["cohort"], k, n)] = {"ratio": num(r["ratio"]), "opp": num(r["de_conf_opp"])}
cohorts = [c for c in COHORT if any(key[0] == c for key in val)] + sorted({key[0] for key in val} - set(COHORT))
sizes = {c: sorted({n for (cc, _, n) in val if cc == c}) for c in cohorts}
keys = [k for k in NOPILOT + PILOT if any(key[1] == k for key in val)]
nop = [k for k in NOPILOT if k in keys]
pil = [k for k in PILOT if k in keys]
dodge = {k: (j - (len(nop) - 1) / 2) * 0.13 for j, k in enumerate(nop)}
dodge.update({k: (j - (len(pil) - 1) / 2) * 0.11 for j, k in enumerate(pil)})


def get(c, k, n, m):
    v = val.get((c, k, n))
    return None if v is None else v[m]


def mk(k):
    lab, col, sym = METHODS[k]
    filled = not sym.endswith("open")
    return dict(color=col, symbol=sym, size=7.5 if k == "method" else 6.5, line=dict(color=col, width=0.6 if filled else 1.6))


# panels: a, one axis per cohort with a width set by its number of pilot sizes; b, the first cohort
bco = "luoma" if "luoma" in cohorts else cohorts[0]
na = [len(sizes[c]) for c in cohorts]
nb = len(sizes[bco])
GAP_A, GAP_B = 0.045, 0.13                                  # between cohort axes, and before panel b (room for its y axis)
unit = (1 - GAP_A * (len(cohorts) - 1) - GAP_B) / (sum(na) + nb)
doms, x = [], 0.0
for n_ in na:
    doms.append([x, x + unit * n_]); x += unit * n_ + GAP_A
x += GAP_B - GAP_A
dom_b = [x, 1.0]
fig = make_subplots(1, len(cohorts) + 1)
idx = lambda c, n: sizes[c].index(n)


def draw(col, c, m, scale, legend):
    for k in keys:
        pts = [(idx(c, n) + dodge[k], scale * get(c, k, n, m)) for n in sizes[c] if get(c, k, n, m) is not None]
        if not pts:
            continue
        fig.add_trace(go.Scatter(x=[p[0] for p in pts], y=[p[1] for p in pts], mode="lines+markers" if k in pil else "markers",
                                 name=METHODS[k][0], legendgroup=k, showlegend=legend, marker=mk(k), cliponaxis=False,
                                 line=dict(color=METHODS[k][1], width=1.4)), 1, col)


ratios = [v["ratio"] for v in val.values() if v["ratio"] is not None]
ytop = max(ratios + [1.0]) * 1.08
for i, c in enumerate(cohorts):
    draw(i + 1, c, "ratio", 1, i == 0)
    lab, col, _ = METHODS["replicate"]
    fig.add_trace(go.Scatter(x=[-0.45, len(sizes[c]) - 0.55], y=[1, 1], mode="lines", name=lab, legendgroup="replicate",
                             showlegend=i == 0, line=dict(color=col, width=1, dash="dot")), 1, i + 1)
draw(len(cohorts) + 1, bco, "opp", 100, False)

layout(fig, 180, 116, l=52, r=10, t=50, b=142)
for i, c in enumerate(cohorts + [bco]):
    ax = i + 1
    d = doms[i] if i < len(cohorts) else dom_b
    fig.update_xaxes(domain=d, range=[-0.45, len(sizes[c]) - 0.55], tickvals=list(range(len(sizes[c]))),
                     ticktext=[str(n) for n in sizes[c]], row=1, col=ax)
    # axis break between zero and the first pilot size
    if 0 in sizes[c] and len(sizes[c]) > 1:
        xb = d[0] + (d[1] - d[0]) * (0.5 + 0.45) / (len(sizes[c]) - 0.1)
        for dx in (-0.004, 0.004):
            fig.add_shape(type="line", xref="paper", yref="paper", x0=xb + dx - 0.003, x1=xb + dx + 0.003, y0=-0.016, y1=0.016,
                          line=dict(color=BLACK, width=1))
for i in range(len(cohorts)):
    fig.update_yaxes(range=[-0.025 * ytop, ytop], dtick=0.2 if ytop > 0.6 else 0.1, showticklabels=i == 0, row=1, col=i + 1)
fig.update_yaxes(title_text="Replicate-normalised correlation", title_standoff=6, row=1, col=1)

opp = [100 * get(bco, k, n, "opp") for k in keys for n in sizes[bco] if get(bco, k, n, "opp") is not None]
lo, hi = math.log10(min(opp)), math.log10(max(opp))
pad = 0.1 * (hi - lo)
rng = [lo - pad, hi + pad]
tv = [m * 10 ** e for e in range(math.floor(rng[0]), math.ceil(rng[1]) + 1) for m in (1, 2, 3, 5) if rng[0] <= math.log10(m * 10 ** e) <= rng[1]]
fig.update_yaxes(type="log", range=rng, tickvals=tv, ticktext=["%g" % t for t in tv], row=1, col=len(cohorts) + 1)
fig.update_yaxes(title_text="Sign discordance among calls with |z| > 3 (%)", title_standoff=4, row=1, col=len(cohorts) + 1)


def note(text, x, y, yshift=0, size=12, anchor="center", yanchor="top"):
    fig.add_annotation(text=text, xref="paper", yref="paper", x=x, y=y, yshift=yshift, xanchor=anchor, yanchor=yanchor,
                       showarrow=False, font=dict(family=FONT, size=size, color=BLACK))


# x axis titles and cohort headers
note("Calibration set size (profiles)", (doms[0][0] + doms[-1][1]) / 2, 0, -27)
note("Calibration set size (profiles)", sum(dom_b) / 2, 0, -27)
for i, c in enumerate(cohorts + [bco]):
    d = doms[i] if i < len(cohorts) else dom_b
    sub = DATASETS[c][0] if c in DATASETS else ""
    note(f"{COHORT.get(c, c)}<br><span style='font-size:11px'>{sub}</span>", sum(d) / 2, 1, 4, 11, yanchor="bottom")

H_PX = fig.layout.height - fig.layout.margin.t - fig.layout.margin.b
fig.update_layout(legend=dict(orientation="h", x=-40 / (fig.layout.width - 62), xanchor="left", y=-56 / H_PX, yanchor="top", entrywidthmode="pixels",
                              entrywidth=250, traceorder="normal", itemsizing="trace", tracegroupgap=0))
W_PX = fig.layout.width - 62
letter(fig, "a", -48 / W_PX, 1 + 30 / H_PX)
letter(fig, "b", dom_b[0] - 52 / W_PX, 1 + 30 / H_PX)
save(fig, OUT, "FigurePatients")
