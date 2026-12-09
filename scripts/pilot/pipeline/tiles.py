"""Annotated tile panels shared by the result figures: test datasets as rows, methods as columns, the value written in
every tile and the colour scaled within the panel. The column of CalPanel is framed."""
import math
import plotly.graph_objects as go
from result_style import BLACK, GREY, FONT, DATASETS

# short column labels, defined in the figure legends
SHORT = {"knn": "k-NN", "sparse": "OMP", "atlas_only": "Ref.", "ref": "Ref.", "softimpute": "MC", "mc": "MC",
         "method": "<b>CalPanel</b>", "repA": "Rep. A", "replicate_floor": "Rep.", "replicate_B": "Rep. B", "permuted": "Perm."}
GOOD = [[0, "#ffffff"], [1, "#8f97fc"]]     # white to light Plotly blue, higher is better
BAD = [[0, "#ffffff"], [1, "#f6a08f"]]      # white to light Plotly red, higher is worse


def rows_of(datasets):
    """Rows top to bottom: a header row (None, group) before each group, then (dataset, group) rows in DATASETS order."""
    order = [d for d in DATASETS if d in datasets] + [d for d in datasets if d not in DATASETS]
    out = []
    for d in order:
        g = DATASETS[d][1] if d in DATASETS else "Further test datasets"
        if not out or out[-1][1] != g:
            out.append((None, g))
        out.append((d, g))
    return out


def fmt(v, kind):
    if v is None:
        return ""
    if kind == "pct":
        return "0" if v == 0 else (f"{v:.2f}" if v < 1 else f"{v:.1f}" if v < 10 else f"{v:.0f}")
    return f"{v:.2f}"


def panel(fig, col, order, cols, val, scale, kind="num", log=False, frame="method", title=None, xref_n=None, row=1, ncols=None, labels=None):
    """One tile panel in subplot column col. val(d, c) gives the value or None. Rows top to bottom in order."""
    z, txt = [], []
    for d, _ in order:
        zr, tr = [], []
        for c in cols:
            v = val(d, c) if d is not None else None
            zr.append(None if v is None else (math.log10(max(v, 1e-3)) if log else v))
            tr.append(fmt(v, kind))
        z.append(zr); txt.append(tr)
    flat = [x for r in z for x in r if x is not None]
    lo, hi = (min(flat), max(flat)) if flat else (0, 1)
    fig.add_trace(go.Heatmap(z=z, x=list(range(len(cols))), y=list(range(len(order))), text=txt, texttemplate="%{text}",
                             textfont=dict(family=FONT, size=10, color=BLACK), colorscale=scale, zmin=lo, zmax=hi,
                             showscale=False, xgap=1.5, ygap=1.5, hoverinfo="skip"), row, col)
    fig.update_xaxes(tickvals=list(range(len(cols))), ticktext=[SHORT.get(c, c) for c in cols], side="top", showline=False,
                     ticks="", tickangle=0, tickfont=dict(family=FONT, size=9.5, color=BLACK), range=[-0.5, len(cols) - 0.5], row=row, col=col)
    fig.update_yaxes(range=[len(order) - 0.5, -0.5], showline=False, ticks="", row=row, col=col)
    if labels is not None:
        txt = [f"<b>{g}</b>" if d is None else labels.get(d, DATASETS[d][0] if d in DATASETS else d) for d, g in order]
        fig.update_yaxes(tickvals=list(range(len(order))), ticktext=txt, showticklabels=True,
                         tickfont=dict(family=FONT, size=10.5, color=BLACK), row=row, col=col)
    if frame in cols:
        j = cols.index(frame)
        n = xref_n or ((row - 1) * (ncols or 1) + col)
        ax = "" if n == 1 else str(n)
        fig.add_shape(type="rect", x0=j - 0.5, x1=j + 0.5, y0=-0.5, y1=len(order) - 0.5, xref=f"x{ax}", yref=f"y{ax}",
                      line=dict(color=BLACK, width=1.6))
    if title:
        n = xref_n or ((row - 1) * (ncols or 1) + col)
        ax = "" if n == 1 else str(n)
        fig.add_annotation(text=title, xref=f"x{ax} domain", yref=f"y{ax} domain", x=0.5, y=0, yshift=-6, xanchor="center", yanchor="top",
                           showarrow=False, font=dict(family=FONT, size=11, color=BLACK))


def row_labels(fig, order, labels=None):
    """Dataset labels on the left of the first panel, group names in bold on the header rows."""
    labels = labels or {}
    txt = [f"<b>{g}</b>" if d is None else labels.get(d, DATASETS[d][0] if d in DATASETS else d) for d, g in order]
    fig.update_yaxes(tickvals=list(range(len(order))), ticktext=txt, tickfont=dict(family=FONT, size=10.5, color=BLACK), row=1, col=1)


def clean(fig):
    """After layout(): no axis lines or ticks on tile panels."""
    fig.update_xaxes(showline=False, ticks="", tickangle=0)
    fig.update_yaxes(showline=False, ticks="")
