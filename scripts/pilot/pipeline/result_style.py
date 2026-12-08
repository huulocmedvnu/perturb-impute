"""Shared style of the result figures: method colours and labels, dataset labels, axis style, export.
Every result figure script imports this module so that a method has one colour and one name in all figures."""
import csv, json, os
import plotly.io as pio

pio.kaleido.scope.mathjax = None
BLACK, GREY, LIGHT = "#111111", "#9a9a9a", "#d9d9d9"
REF = "#595959"          # reference lines and secondary text, contrast 7:1 on white
FONT = "Arial"

# method key (column prefix in the summary tables) -> label, colour, marker symbol
METHODS = {
    "knn":           ("k-nearest-neighbour regression", "#FFA15A", "triangle-up-open"),
    "sparse":        ("Orthogonal matching pursuit", "#FF6692", "square-open"),
    "atlas_only":    ("Reference covariance, no calibration set", "#19D3F3", "diamond-open"),
    "softimpute":    ("Matrix completion", "#AB63FA", "x-thin-open"),
    "softimpute_atlas": ("Matrix completion with reference rows", "#B6E880", "cross-thin-open"),
    "random":        ("Proposed method, random calibration set", "#00CC96", "circle-open"),
    "method":        ("Proposed method", "#636EFA", "circle"),
    "shallow":       ("Shallower whole-transcriptome sequencing", GREY, "circle"),
    "panel":         ("Proposed method, panel", "#636EFA", "circle"),
    "panel_cost":    ("Proposed method, read-cost-weighted panel", "#EF553B", "diamond"),
    "replicate":     ("Split-half replicate", BLACK, "x"),
}

# dataset key -> short label, group
DATASETS = {
    "RPE1": ("RPE1", "Cell lines, CRISPRi"), "HepG2": ("HepG2", "Cell lines, CRISPRi"), "Jurkat": ("Jurkat", "Cell lines, CRISPRi"),
    "HCT116": ("HCT116", "Cell lines, CRISPRi"), "HEK293T": ("HEK293T", "Cell lines, CRISPRi"),
    "KOLF_strong": ("iPSC", "iPSC and primary cells"), "CD4T_Rest": ("CD4 T, rest", "iPSC and primary cells"),
    "CD4T_Stim8hr": ("CD4 T, 8 h", "iPSC and primary cells"), "CD4T_Stim48hr": ("CD4 T, 48 h", "iPSC and primary cells"),
    "K562_CRISPRa": ("K562 CRISPRa", "CRISPRa and drugs"), "drug_K562": ("K562 drugs", "CRISPRa and drugs"),
    "drug_A549": ("A549 drugs", "CRISPRa and drugs"), "drug_MCF7": ("MCF7 drugs", "CRISPRa and drugs"),
    "luoma": ("Head and neck cancer, PBMC", "Patients"), "feline": ("Breast cancer, biopsies", "Patients"),
}


def rd(sdir, name):
    with open(os.path.join(sdir, name)) as h:
        return list(csv.DictReader(h, delimiter="\t"))


def numbers(sdir):
    p = os.path.join(sdir, "numbers.json")
    return json.load(open(p)) if os.path.exists(p) else {}


def axes(fig):
    """Black axis lines and ticks, no grid, no zero line."""
    kw = dict(showgrid=False, zeroline=False, showline=True, linecolor=BLACK, linewidth=1, ticks="outside", ticklen=4,
              tickcolor=BLACK, tickfont=dict(family=FONT, color=BLACK, size=11), title_font=dict(family=FONT, color=BLACK, size=12))
    fig.update_xaxes(**kw)
    fig.update_yaxes(**kw)
    return fig


def layout(fig, w_mm=180, h_mm=120, **margin):
    """Figure size in mm at 96 px per inch; exported at scale 600/96 for 600 dpi."""
    px = lambda mm: round(mm / 25.4 * 96)
    m = dict(l=60, r=20, t=30, b=50); m.update(margin)
    fig.update_layout(template="plotly_white", width=px(w_mm), height=px(h_mm), margin=m, plot_bgcolor="white", paper_bgcolor="white",
                      font=dict(family=FONT, size=11, color=BLACK), legend=dict(font=dict(family=FONT, size=11, color=BLACK)))
    return axes(fig)


def letter(fig, text, x, y):
    """Bold lowercase panel letter in paper coordinates."""
    fig.add_annotation(text=f"<b>{text}</b>", x=x, y=y, xref="paper", yref="paper", showarrow=False, xanchor="left", yanchor="bottom",
                       font=dict(family=FONT, size=14, color=BLACK))


def save(fig, out_dir, name):
    os.makedirs(out_dir, exist_ok=True)
    fig.write_image(os.path.join(out_dir, name + ".png"), scale=600 / 96)
    fig.write_image(os.path.join(out_dir, name + ".pdf"))
    print("wrote", os.path.join(out_dir, name + ".png"))
