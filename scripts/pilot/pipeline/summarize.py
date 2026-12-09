"""Summary tables and the numbers quoted in the manuscript, from the result tables of reproduce.sh.
Usage: python3 summarize.py RESULT_DIR OUT_DIR Z2_DIR   (RESULT_DIR holds design/, excl/, feline/, luoma/, and if present
shallow/, design_cost/, share/, panels/, panels_cost/, panel_k.txt, panelsize.tsv or panelsize/; Z2_DIR the converted cohorts)
Writes OUT_DIR/screens.tsv, curve.tsv, components.tsv, loso.tsv, de.tsv, patients.tsv, cost.tsv, panelsize.tsv and numbers.json."""
import math, csv, glob, json, os, statistics as st, sys
from collections import defaultdict

RES, OUT, Z2 = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
ORDER = ["RPE1", "HepG2", "Jurkat", "HCT116", "HEK293T", "KOLF_strong", "CD4T_Rest", "CD4T_Stim8hr",
         "CD4T_Stim48hr", "K562_CRISPRa", "drug_K562", "drug_A549", "drug_MCF7"]
METHOD = ("panel_strength", "multi")


def fl(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")


def load(d):
    """rows[screen][(n_pilot, selection, model)] = list of dicts, one per split"""
    R = defaultdict(lambda: defaultdict(list))
    for f in sorted(glob.glob(f"{d}/*.imp.tsv")):
        with open(f) as h:
            for r in csv.DictReader(h, delimiter="\t"):
                R[r["screen"]][(int(r["n_pilot"]), r["selection"], r["model"])].append(r)
    return R


def mean(rows, k):
    v = [fl(r.get(k) or "") for r in rows]
    v = [x for x in v if x == x]
    return st.mean(v) if v else float("nan")



D = load(f"{RES}/design")
X = load(f"{RES}/excl")
screens = [s for s in ORDER if s in D]
num = {"n_screens": len(screens)}

# per-screen table: ratio of every method, mean over the three splits
cols = [("knn", (0, "none", "knn_atlas")), ("sparse", (0, "none", "sparse_atlas")),
        ("atlas_only", (0, "none", "atlas_nopilot"))]
for n in (25, 50, 100, 200, 400):
    cols += [(f"method_{n}", (n, *METHOD)), (f"random_{n}", (n, "random", "multi"))]
for n in (25, 50, 100):
    cols += [(f"softimpute_{n}", (n, "panel_strength", "softimpute")), (f"softimpute_atlas_{n}", (n, "panel_strength", "softimpute_atlas")),
             (f"kernel_{n}", (n, "panel_strength", "multi_kernel")), (f"pilot_only_{n}", (n, "panel_strength", "pilot_only"))]
tab = {}
with open(f"{OUT}/screens.tsv", "w") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(["screen", "test_responders", "pilot_responders_100", "random_pilot_responders_100"] + [c for c, _ in cols])
    for s in screens:
        R = D[s]
        tab[s] = {c: mean(R[k], "ratio") if R.get(k) else float("nan") for c, k in cols}
        m100 = R[(100, *METHOD)]
        tab[s]["resp"] = mean(m100, "n_resp")
        w.writerow([s, round(tab[s]["resp"], 1), round(mean(m100, "pilot_resp"), 1), round(mean(R[(100, "random", "multi")], "pilot_resp"), 1)] + [f"{tab[s][c]:.4f}" for c, _ in cols])


def med(c):
    v = [tab[s][c] for s in screens if tab[s][c] == tab[s][c]]
    return st.median(v) if v else float("nan")


def rng(c):
    v = [tab[s][c] for s in screens if tab[s][c] == tab[s][c]]
    return (min(v), max(v)) if v else (float("nan"), float("nan"))


for c, _ in cols:
    num[f"median_{c}"] = round(med(c), 2)
    lo, hi = rng(c)
    num[f"min_{c}"], num[f"max_{c}"] = round(lo, 2), round(hi, 2)
    num[f"nscreens_{c}"] = sum(tab[s][c] == tab[s][c] for s in screens)
for c in ("knn", "sparse", "atlas_only", "softimpute_100", "softimpute_atlas_100", "kernel_100", "random_100", "pilot_only_100"):
    num[f"wins_method100_vs_{c}"] = sum(tab[s]["method_100"] > tab[s][c] for s in screens if tab[s][c] == tab[s][c])
for n in (25, 50, 100):
    num[f"wins_method{n}_vs_softimpute{n}"] = sum(tab[s][f"method_{n}"] > tab[s][f"softimpute_{n}"] for s in screens)
    num[f"wins_method{n}_vs_random{n}"] = sum(tab[s][f"method_{n}"] > tab[s][f"random_{n}"] for s in screens)
# exact two-sided sign test over test datasets: the design at 100 pilot perturbations against each comparator
def sign_p(w, n):
    k = max(w, n - w)
    return min(1., 2 * sum(math.comb(n, i) for i in range(k, n + 1)) / 2 ** n)
def texp(p):
    """P value as LaTeX in scientific notation with two significant digits"""
    if p >= 0.001:
        return f"{p:.2g}"
    m, e = f"{p:.1e}".split("e")
    return f"${m} \\times 10^{{{int(e)}}}$"
SIGNC = ("knn", "sparse", "atlas_only", "softimpute_100", "random_100")
raw = {c: sign_p(num[f"wins_method100_vs_{c}"], len(screens)) for c in SIGNC}
for c in SIGNC:
    num[f"signp_method100_vs_{c}"] = texp(raw[c])
num["signp_max_nopilot"] = texp(max(raw[c] for c in ("knn", "sparse", "atlas_only")))
# Holm adjustment over the sign tests reported in the text
srt = sorted(raw.values()); adj, run = [], 0.
for i, p in enumerate(srt):
    run = max(run, min(1., (len(srt) - i) * p)); adj.append(run)
num["n_sign_tests"] = len(SIGNC)
num["holm_max"] = texp(max(adj))
# median paired difference over test datasets with a distribution-free 95% confidence interval (order statistics of the binomial)
def med_ci(d):
    d = sorted(d); n = len(d); k = 0
    while sum(math.comb(n, i) for i in range(0, k + 1)) / 2 ** n < 0.025:
        k += 1
    return st.median(d), d[k - 1] if k > 0 else d[0], d[n - k] if k > 0 else d[-1]
for c, col in (("atlas_only", "atlas_only"), ("softimpute_100", "softimpute_100"), ("random_100", "random_100"), ("knn", "knn"), ("sparse", "sparse")):
    m, lo, hi = med_ci([tab[s]["method_100"] - tab[s][col] for s in screens])
    num[f"dmed_{c}"], num[f"dlo_{c}"], num[f"dhi_{c}"] = f"{m:.2f}", f"{lo:.2f}", f"{hi:.2f}"
num["screens_gt1_at_100"] = sum(tab[s]["method_100"] > 1 for s in screens)
num["kernel_le_ridge_100"] = sum(tab[s]["kernel_100"] <= tab[s]["method_100"] + 1e-9 for s in screens)
num["first_n_reaching_1"] = {s: next((n for n in (25, 50, 100, 200, 400) if tab[s][f"method_{n}"] >= 1), None) for s in screens}
num["screens_ge_09_at_100"] = sum(tab[s]["method_100"] >= 0.9 for s in screens)
for s in screens:
    for c in ("atlas_only", "method_25", "method_50", "method_100", "softimpute_100", "random_100", "knn", "sparse"):
        num[f"{s}_{c}"] = f"{tab[s][c]:.2f}"
    num[f"{s}_resp"] = round(tab[s]["resp"])

# pilot-size curve for every selection rule with the model of the method
with open(f"{OUT}/curve.tsv", "w") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(["screen", "n_pilot", "selection", "model", "ratio"])
    for s in screens:
        for (n, sel, mod), rows in sorted(D[s].items()):
            if n > 0 and mod in ("multi", "pilot_only", "atlas_k562", "softimpute"):
                w.writerow([s, n, sel, mod, f"{mean(rows, 'ratio'):.4f}"])

# components at 100 pilots: every selection x model (Supplementary Table)
sels = ["random", "k562_strength", "panel_diverse", "panel_strength"]
mods = ["atlas_k562", "multi_atlas_only", "pilot_only", "k562_pilot", "average_pilot", "multi", "k562_pilot_rw", "multi_rw"]
M = {s: {(a, b): mean(D[s][(100, a, b)], "ratio") for a in sels for b in mods if D[s].get((100, a, b))} for s in screens}
with open(f"{OUT}/components.tsv", "w") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(["screen"] + [f"{a}+{b}" for a in sels for b in mods])
    for s in screens:
        w.writerow([s] + [f"{M[s].get((a, b), float('nan')):.4f}" for a in sels for b in mods])

# leave one screen out: the combination with the best mean rank over the other screens
keys = sorted(set.intersection(*[set(M[s]) for s in screens]))
gaps, chosen = [], defaultdict(int)
with open(f"{OUT}/loso.tsv", "w") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(["left_out", "chosen", "ratio_chosen", "ratio_best", "gap"])
    for s in screens:
        oth = [t for t in screens if t != s]
        rank = lambda t, k: sorted((M[t][x] for x in keys), reverse=True).index(M[t][k])
        ch = min(keys, key=lambda k: (st.mean(rank(t, k) for t in oth), k))
        best = max(M[s][k] for k in keys)
        gaps.append(best - M[s][ch]); chosen["+".join(ch)] += 1
        w.writerow([s, "+".join(ch), f"{M[s][ch]:.3f}", f"{best:.3f}", f"{best - M[s][ch]:.3f}"])
num["loso_n_method"] = chosen["+".join(METHOD)]
num["loso_mean_gap"] = round(st.mean(gaps), 3)
num["loso_within_005"] = sum(g <= 0.05 for g in gaps)
num["n_combinations"] = len(keys)
num["components_pilot_only_lt_method"] = sum(M[s][("panel_strength", "pilot_only")] < M[s][METHOD] for s in screens)
# the K562 reference dataset is excluded in the K562 test datasets, where the fixed reference is RPE1: counted elsewhere only
K562SC = {"K562_CRISPRa", "drug_K562"}
num["components_k562_n"] = sum(s not in K562SC for s in screens)
num["components_k562_lt_method"] = sum(M[s][("panel_strength", "k562_pilot")] < M[s][METHOD] for s in screens if s not in K562SC)
num["components_multi_rw_gain_max"] = round(max(M[s][("panel_strength", "multi_rw")] - M[s][METHOD] for s in screens), 3)

# differential expression at 100 pilots (method and comparators)
dk = [("knn", (0, "none", "knn_atlas")), ("sparse", (0, "none", "sparse_atlas")),
      ("atlas_only", (0, "none", "atlas_nopilot")), ("softimpute", (100, "panel_strength", "softimpute")), ("method", (100, *METHOD))]
de = {}
with open(f"{OUT}/de.tsv", "w") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(["screen", "measure"] + [c for c, _ in dk] + ["replicate_floor"])
    for s in screens:
        de[s] = {}
        for meas in ("de_recall", "de_opp", "de_conf_opp"):
            v = {c: mean(D[s][k], meas) for c, k in dk}
            de[s][meas] = v
            w.writerow([s, meas] + [f"{v[c]:.4f}" for c, _ in dk] + [f"{mean(D[s][(100, *METHOD)], 'rep_conf_opp'):.4f}" if meas == "de_conf_opp" else ""])
        de[s]["floor"] = mean(D[s][(100, *METHOD)], "rep_conf_opp")
for c, _ in dk:
    v = [de[s]["de_conf_opp"][c] for s in screens]
    num[f"de_conf_opp_{c}_min"], num[f"de_conf_opp_{c}_max"] = round(100 * min(v), 1), round(100 * max(v), 1)
    r = [de[s]["de_recall"][c] for s in screens]
    num[f"de_recall_{c}_median"] = round(100 * st.median(r), 1)
num["de_conf_opp_method_lt_atlas_only"] = sum(de[s]["de_conf_opp"]["method"] < de[s]["de_conf_opp"]["atlas_only"] for s in screens)
num["de_recall_method_gt_atlas_only"] = sum(de[s]["de_recall"]["method"] > de[s]["de_recall"]["atlas_only"] for s in screens)
fl_ = [de[s]["floor"] for s in screens]
num["rep_floor_min"], num["rep_floor_max"] = round(100 * min(fl_), 1), round(100 * max(fl_), 1)

# test targets removed from every atlas
ex = {s: mean(X[s][(100, *METHOD)], "ratio") for s in screens if X.get(s) and X[s].get((100, *METHOD))}
num["excl_max_abs_change"] = round(max(abs(ex[s] - tab[s]["method_100"]) for s in ex), 3) if ex else None
num["excl_median"] = round(st.median(ex.values()), 2) if ex else None
with open(f"{OUT}/excl.tsv", "w") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(["screen", "method_100", "method_100_targets_removed"])
    for s in ex:
        w.writerow([s, f"{tab[s]['method_100']:.3f}", f"{ex[s]:.3f}"])

# patients
with open(f"{OUT}/patients.tsv", "w") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(["cohort", "n_pilot", "selection", "model", "splits", "ratio", "de_conf_opp"])
    for p in ("luoma", "feline"):
        P = load(f"{RES}/{p}")
        for s in P:
            for (n, sel, mod), rows in sorted(P[s].items()):
                if n == 0 and mod != "published" or sel in ("panel_strength", "random") and mod in ("multi", "softimpute", "softimpute_atlas", "multi_kernel", "pilot_only"):
                    w.writerow([p, n, sel, mod, len(rows), f"{mean(rows, 'ratio'):.3f}", f"{mean(rows, 'de_conf_opp'):.4f}"])
                    key = f"{p}_{n}_{sel}_{mod}"
                    num[key] = round(mean(rows, "ratio"), 2)
                    num[key + "_conf_opp"] = round(100 * mean(rows, "de_conf_opp"), 1)
                    num[key + "_resp"] = round(mean(rows, "n_resp"))
pr = [mean(D[s][(100, *METHOD)], "pilot_resp") for s in screens]; rr = [mean(D[s][(100, "random", "multi")], "pilot_resp") for s in screens]
num["pilot_resp_method_median"], num["pilot_resp_random_median"] = round(st.median(pr)), round(st.median(rr))
num["pilot_resp_method_gt_random"] = sum(a > b for a, b in zip(pr, rr))
num["test_resp_min"], num["test_resp_max"] = round(min(tab[s]["resp"] for s in screens)), round(max(tab[s]["resp"] for s in screens))
for p in ("luoma", "feline"):
    with open(f"{Z2}/{p}.meta.tsv") as h:
        names = [l.split("\t")[0] for l in h.read().splitlines()[1:]]
    num[f"{p}_profiles"] = len(names); num[f"{p}_patients"] = len({x.split("|")[0] for x in names})
# sequencing cost: the share of the reads on the panel genes (control cells), pilots sequenced whole,
# compared with the same cells sequenced to a fraction p of the reads (RESULT_DIR/shallow, share/, panels/, panels_cost/)
COSTS = ["KOLF_strong", "drug_MCF7", "drug_A549", "drug_K562", "K562_CRISPRa"]
if os.path.isdir(f"{RES}/shallow"):
    def share(sc, pdir):
        w = {r["gene"]: float(r["share"]) for r in csv.DictReader(open(f"{RES}/share/{sc}.ctrl.tsv"), delimiter="\t")}
        return sum(w.get(r["gene_symbol"], 0.) for r in csv.DictReader(open(f"{RES}/{pdir}/{sc}.tsv"), delimiter="\t"))
    C = load(f"{RES}/design_cost")
    rows_c = []
    for sc in COSTS:
        N = sum(1 for _ in open(f"{RES}/share/{sc}.meta.tsv")) - 1
        sh = defaultdict(list)
        for r in csv.DictReader(open(f"{RES}/shallow/{sc}.imp.tsv"), delimiter="\t"):
            if r["model"] == "shallow":
                sh[float(r["base"])].append(r)
        for p in sorted(sh):
            rows_c.append([sc, N, "shallow", "", f"{p:.2f}", f"{mean(sh[p], 'ratio'):.3f}"])
        for arm, R, pdir in (("panel", D, "panels"), ("panel_cost", C, "panels_cost")):
            f = share(sc, pdir); num[f"share_{arm}_{sc}"] = round(100 * f, 1)
            for n in (25, 50, 100, 200, 400):
                rr = R.get(sc, {}).get((n, *METHOD))
                if rr:
                    rows_c.append([sc, N, arm, n, f"{f * (1 - n / N) + n / N:.3f}", f"{mean(rr, 'ratio'):.3f}"])
        num[f"n_perts_{sc}"] = N
    with open(f"{OUT}/cost.tsv", "w") as h:
        w = csv.writer(h, delimiter="\t"); w.writerow(["screen", "n_perturbations", "arm", "n_pilot", "cost", "ratio"]); w.writerows(rows_c)
    # shallow ratio at the cost of each design point, by linear interpolation between thinning levels
    def interp(sc, c):
        pts = sorted((float(r[4]), float(r[5])) for r in rows_c if r[0] == sc and r[2] == "shallow")
        if c <= pts[0][0]: return pts[0][1] * c / pts[0][0]
        for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
            if c <= x1: return y0 + (y1 - y0) * (c - x0) / (x1 - x0)
        return float("nan")
    for r in rows_c:
        if r[2] != "shallow" and r[3] == 100:
            k = f"{r[2]}_{r[0]}_100"; num[k + "_cost"] = round(100 * float(r[4])); num[k + "_ratio"] = round(float(r[5]), 2); num[k + "_shallow"] = round(interp(r[0], float(r[4])), 2)
# panel size: leave-one-reference-out curve and the size chosen by the one-standard-error rule (panelsize.py)
if os.path.exists(f"{RES}/panel_k.txt"):
    num["panel_k"] = int(open(f"{RES}/panel_k.txt").read().strip())
ps = None
if os.path.exists(f"{RES}/panelsize.tsv"):
    with open(f"{RES}/panelsize.tsv") as h:
        ps = list(csv.DictReader(h, delimiter="\t"))
elif glob.glob(f"{RES}/panelsize/*/bench.tsv"):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import panelsize
    folds, rows, k, _ = panelsize.curve(panelsize.read_folds(RES))
    panelsize.write(RES, folds, rows, k, f"{OUT}/panelsize.tsv")
    with open(f"{OUT}/panelsize.tsv") as h:
        ps = list(csv.DictReader(h, delimiter="\t"))
if ps:
    with open(f"{OUT}/panelsize.tsv", "w") as h:
        w = csv.DictWriter(h, fieldnames=list(ps[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(ps)
    folds = [c for c in ps[0] if c not in ("budget", "mean", "se", "chosen")]
    kc = next(int(r["budget"]) for r in ps if r["chosen"] == "1")
    if "panel_k" in num and num["panel_k"] != kc:
        raise SystemExit(f"panel_k.txt ({num['panel_k']}) differs from the size chosen in panelsize.tsv ({kc})")
    num["panel_k"] = kc
    top = max(ps, key=lambda r: (float(r["mean"]), -int(r["budget"])))
    num["panelsize_n_folds"] = len(folds)
    num["panelsize_min_budget"], num["panelsize_max_budget"] = min(int(r["budget"]) for r in ps), max(int(r["budget"]) for r in ps)
    num["panelsize_k_at_max"] = int(top["budget"])
    num["panelsize_max_mean"] = round(float(top["mean"]), 3)
    num["panelsize_se_at_max"] = round(float(top["se"]), 3)
    num["panelsize_threshold"] = round(float(top["mean"]) - float(top["se"]), 3)
    for r in ps:
        b = int(r["budget"])
        num[f"panelsize_mean_{b}"] = round(float(r["mean"]), 3)
        num[f"panelsize_se_{b}"] = round(float(r["se"]), 3)
    kr = next(r for r in ps if r["chosen"] == "1")
    num["panelsize_mean_k"], num["panelsize_se_k"] = round(float(kr["mean"]), 3), round(float(kr["se"]), 3)
    num["panelsize_min_fold_k"], num["panelsize_max_fold_k"] = round(min(float(kr[f]) for f in folds), 3), round(max(float(kr[f]) for f in folds), 3)
# downstream analyses on predicted profiles, each against the same analysis on replicate B (mean over splits)
DS = f"{RES}/downstream"
if os.path.isdir(DS):
    def rdt(n):
        with open(f"{DS}/{n}") as h:
            return list(csv.DictReader(h, delimiter="\t"))
    def agg(rows, keys, val):
        d = defaultdict(list)
        for r in rows:
            v = fl(r[val])
            if v == v:
                d[tuple(r[k] for k in keys)].append(v)
        return {k: st.mean(v) for k, v in d.items()}
    KD = ("method", "ref", "mc", "repA")
    cx = rdt("complex.tsv"); en = rdt("enrich.tsv"); gn = rdt("genes.tsv"); pw = rdt("pathways.tsv")
    ca = {v: agg(cx, ("screen", "kind"), v) for v in ("auroc", "auroc_meas", "auroc_perm", "sim_corr")}
    # complexes: test datasets with at least 5 same-complex pairs in each of the three splits
    npos = defaultdict(list)
    for r in cx:
        if r["kind"] == "method":
            npos[r["screen"]].append(int(r["n_pos"]))
    cs = [s for s in screens if len(npos[s]) == 3 and min(npos[s]) >= 5]
    ea = {v: agg(en, ("screen", "kind", "library"), v) for v in ("precision_matched", "recall", "discord", "z_corr", "null_rate_pred", "null_rate_meas", "sig_pred", "sig_meas")}
    ga = agg([r for r in gn if r["gene"] in ("TOP500_MEDIAN", "ALL_MEDIAN")], ("screen", "kind", "gene"), "spearman")
    mk = [r for r in gn if r["screen"].startswith("CD4T") and r["gene"] not in ("TOP500_MEDIAN", "ALL_MEDIAN")]
    ma = agg(mk, ("kind",), "spearman"); mo = agg(mk, ("kind",), "top20_overlap")
    pa = {v: agg(pw, ("screen", "kind", "pathway"), v) for v in ("corr", "sign_agree", "mean_z_pred", "mean_z_meas")}
    with open(f"{OUT}/downstream.tsv", "w") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(["screen", "analysis", "measure"] + list(KD) + ["replicate_B", "permuted"])
        for s in screens:
            if s in cs:
                w.writerow([s, "complexes", "auroc"] + [f"{ca['auroc'].get((s, k), float('nan')):.4f}" for k in KD] + [f"{ca['auroc_meas'][(s, 'method')]:.4f}", f"{ca['auroc_perm'][(s, 'method')]:.4f}"])
                w.writerow([s, "complexes", "similarity_corr"] + [f"{ca['sim_corr'].get((s, k), float('nan')):.4f}" for k in KD] + ["", ""])
            for lib in ("hallmark", "gobp"):
                for v in ("precision_matched", "recall", "discord", "z_corr"):
                    if (s, "method", lib) in ea[v]:
                        w.writerow([s, f"enrichment_{lib}", v] + [f"{ea[v].get((s, k, lib), float('nan')):.4f}" for k in KD] + ["", ""])
                if (s, "method", lib) in ea["null_rate_pred"]:
                    w.writerow([s, f"enrichment_{lib}", "null_rate"] + [f"{ea['null_rate_pred'].get((s, k, lib), float('nan')):.5f}" for k in KD] + [f"{ea['null_rate_meas'][(s, 'method', lib)]:.5f}", ""])
            if (s, "method", "TOP500_MEDIAN") in ga:
                w.writerow([s, "regulators", "spearman_top500"] + [f"{ga.get((s, k, 'TOP500_MEDIAN'), float('nan')):.4f}" for k in KD] + ["", ""])
        for p in ("luoma", "feline"):
            for (sc, k, pwn), v in sorted(pa["sign_agree"].items()):
                if sc == p:
                    w.writerow([p, f"pathway {pwn}", f"{k}_sign_agree_corr"] + [f"{v:.3f}", f"{pa['corr'][(sc, k, pwn)]:.3f}", f"{pa['mean_z_pred'][(sc, k, pwn)]:.2f}", f"{pa['mean_z_meas'][(sc, k, pwn)]:.2f}", "", ""])
    md = lambda d, keys: round(st.median([d[k] for k in keys if k in d]), 2)
    num["ds_complex_screens"] = len(cs)
    for k in KD:
        num[f"ds_complex_auroc_{k}"] = md(ca["auroc"], [(s, k) for s in cs])
        num[f"ds_complex_simcorr_{k}"] = md(ca["sim_corr"], [(s, k) for s in cs])
        for lib in ("hallmark", "gobp"):
            for v in ("precision_matched", "recall", "z_corr"):
                num[f"ds_{lib}_{v}_{k}"] = md(ea[v], [(s, k, lib) for s in screens])
            num[f"ds_{lib}_discord_{k}"] = round(100 * st.median([ea["discord"][(s, k, lib)] for s in screens if (s, k, lib) in ea["discord"]]), 1)
            num[f"ds_{lib}_sigratio_{k}"] = round(st.median([ea["sig_pred"][(s, k, lib)] / max(ea["sig_meas"][(s, k, lib)], 1) for s in screens if (s, k, lib) in ea["sig_pred"]]), 1)
            num[f"ds_{lib}_nullrate_{k}"] = round(100 * st.median([ea["null_rate_pred"][(s, k, lib)] for s in screens if (s, k, lib) in ea["null_rate_pred"]]), 2)
        num[f"ds_reg_top500_{k}"] = md(ga, [(s, k, "TOP500_MEDIAN") for s in screens])
        num[f"ds_cd4_marker_spearman_{k}"] = round(ma.get((k,), float("nan")), 2)
        num[f"ds_cd4_marker_top20_{k}"] = round(mo.get((k,), float("nan")), 1)
    num["ds_complex_auroc_meas"] = md(ca["auroc_meas"], [(s, "method") for s in cs])
    num["ds_complex_auroc_perm"] = md(ca["auroc_perm"], [(s, "method") for s in cs])
    num["ds_complex_method_ge_meas"] = sum(ca["auroc"][(s, "method")] >= ca["auroc_meas"][(s, "method")] - 0.02 for s in cs)
    for lib in ("hallmark", "gobp"):
        num[f"ds_{lib}_nullrate_meas"] = round(100 * st.median([ea["null_rate_meas"][(s, "method", lib)] for s in screens if (s, "method", lib) in ea["null_rate_meas"]]), 2)
        num[f"ds_{lib}_pm_method_ge_repA"] = sum(ea["precision_matched"][(s, "method", lib)] >= ea["precision_matched"][(s, "repA", lib)] for s in screens if (s, "method", lib) in ea["precision_matched"])
    num["ds_cd4_markers_n"] = len({r["gene"] for r in mk})
    for k in KD:
        lp = [v for (sc, kk, _), v in pa["sign_agree"].items() if sc == "luoma" and kk == k]
        if lp:
            num[f"ds_luoma_sign_agree_{k}"] = round(100 * st.mean(lp))
            num[f"ds_luoma_path_corr_{k}"] = round(st.mean([v for (sc, kk, _), v in pa["corr"].items() if sc == "luoma" and kk == k]), 2)
# further test datasets: the design at the largest calibration set of the dataset (100, or 50 when fewer
# perturbations are available outside the test targets) against each comparator at the same size
EXT = ["K562_UPR", "melanoma_KO_Control", "melanoma_KO_IFN", "melanoma_KO_Coculture", "neuron_CRISPRi", "neuron_CRISPRa", "KOLF_chrom", "KOLF_metab"]
if os.path.isdir(f"{RES}/design_ext"):
    DE = load(f"{RES}/design_ext")
    ext = [s for s in EXT if s in DE]
    et = {}
    with open(f"{OUT}/screens_ext.tsv", "w") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(["screen", "n_calibration", "test_responders", "method", "atlas_only", "knn", "sparse", "softimpute", "random"])
        for sc in ext:
            R = DE[sc]
            n = max((k[0] for k in R if k[1:] == METHOD), default=0)
            if n == 0:
                continue
            g = lambda k: mean(R[k], "ratio") if R.get(k) else float("nan")
            et[sc] = {"n": n, "resp": mean(R[(n, *METHOD)], "n_resp"), "method": g((n, *METHOD)), "atlas_only": g((0, "none", "atlas_nopilot")),
                      "knn": g((0, "none", "knn_atlas")), "sparse": g((0, "none", "sparse_atlas")),
                      "softimpute": g((n, "panel_strength", "softimpute")), "random": g((n, "random", "multi"))}
            w.writerow([sc, n, round(et[sc]["resp"], 1)] + [f"{et[sc][c]:.4f}" for c in ("method", "atlas_only", "knn", "sparse", "softimpute", "random")])
    num["ext_n"] = len(et)
    num["ext_n100"] = sum(v["n"] == 100 for v in et.values())
    for c in ("method", "atlas_only", "knn", "sparse", "softimpute", "random"):
        v = [et[sc][c] for sc in et if et[sc][c] == et[sc][c]]
        num[f"ext_median_{c}"] = round(st.median(v), 2) if v else float("nan")
        num[f"ext_min_{c}"], num[f"ext_max_{c}"] = (round(min(v), 2), round(max(v), 2)) if v else (float("nan"), float("nan"))
    for c in ("atlas_only", "knn", "sparse", "softimpute", "random"):
        ok = [sc for sc in et if et[sc][c] == et[sc][c]]
        wn = sum(et[sc]["method"] > et[sc][c] for sc in ok)
        num[f"ext_wins_vs_{c}"], num[f"ext_ncmp_{c}"] = wn, len(ok)
        num[f"ext_signp_vs_{c}"] = texp(sign_p(wn, len(ok))) if ok else "NA"
    for sc in et:
        for c in ("method", "atlas_only", "knn", "sparse", "softimpute", "random"):
            num[f"{sc}_ext_{c}"] = f"{et[sc][c]:.2f}"
        num[f"{sc}_ext_n"] = et[sc]["n"]
        num[f"{sc}_ext_resp"] = f"{et[sc]['resp']:.0f}"
    # all test datasets together: the 13 at 100 calibration perturbations and the further datasets at their largest size
    allr = [tab[sc]["method_100"] - tab[sc]["atlas_only"] for sc in screens] + [et[sc]["method"] - et[sc]["atlas_only"] for sc in et]
    num["all_n"] = len(allr)
    num["all_wins_vs_atlas_only"] = sum(d > 0 for d in allr)
    num["all_signp_vs_atlas_only"] = texp(sign_p(num["all_wins_vs_atlas_only"], len(allr)))

# pre-specified published findings: a finding is present in the measured data when the held-out replicate B has the
# expected direction and differs from random gene sets (P < 0.05); it is reproduced by a profile when that profile does too
if os.path.exists(f"{RES}/findings/summary.tsv"):
    fr = list(csv.DictReader(open(f"{RES}/findings/summary.tsv"), delimiter="\t"))
    sign = {r["id"]: float(r["sign"]) for r in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "source_data", "pilot_design", "findings", "findings.tsv")), delimiter="\t")} if os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "source_data", "pilot_design", "findings", "findings.tsv")) else {}
    F = {(r["finding"], r["dataset"], r["kind"]): r for r in fr}
    pairs = sorted({(r["finding"], r["dataset"]) for r in fr})
    def ok(f, d, k):
        r = F.get((f, d, k))
        if r is None:
            return None
        return fl(r["median_score"]) * sign.get(f, 1.) > 0 and fl(r["null_p"]) < 0.05
    present = [(f, d) for f, d in pairs if ok(f, d, "repB")]
    num["find_n_pairs"] = len(pairs)
    num["find_n_findings"] = len({f for f, _ in pairs})
    num["find_n_datasets"] = len({d for _, d in pairs})
    num["find_n_present"] = len(present)
    for k in ("method", "ref", "mc", "repA"):
        num[f"find_reproduced_{k}"] = sum(bool(ok(f, d, k)) for f, d in present)
        num[f"find_tested_{k}"] = sum(ok(f, d, k) is not None for f, d in present)
        num[f"find_absent_called_{k}"] = sum(bool(ok(f, d, k)) for f, d in pairs if (f, d) not in present)
    num["find_n_absent"] = len(pairs) - len(present)
    for f, d in pairs:
        for k in ("method", "ref", "mc", "repA", "repB"):
            if (f, d, k) in F:
                num[f"find_{f}_{d}_{k}"] = f"{fl(F[(f, d, k)]['median_score']):.1f}"
    # magnitude: median score of the method closer to replicate B than that of the reference covariance alone
    gap = lambda f, d, k: abs(fl(F[(f, d, k)]["median_score"]) - fl(F[(f, d, "repB")]["median_score"]))
    cl = sum(gap(f, d, "method") < gap(f, d, "ref") for f, d in present)
    num["find_closer_method_vs_ref"] = cl
    num["find_closer_signp"] = texp(sign_p(cl, len(present))) if present else "NA"
    with open(f"{OUT}/findings.tsv", "w") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(["finding", "dataset", "n_perts", "n_genes", "present_in_replicate_B"] + [f"{k}_{v}" for k in ("repB", "repA", "method", "ref", "mc") for v in ("median_score", "null_p", "corr_repB")])
        for f, d in pairs:
            r0 = F.get((f, d, "repB"))
            row = [f, d, r0["n_perts"], r0["n_genes"], int((f, d) in present)]
            for k in ("repB", "repA", "method", "ref", "mc"):
                r = F.get((f, d, k))
                row += [r["median_score"], r["null_p"], r["corr_repB"]] if r else ["", "", ""]
            w.writerow(row)
json.dump(num, open(f"{OUT}/numbers.json", "w"), indent=1, sort_keys=True)
print(f"{len(screens)} screens, {len(num)} numbers -> {OUT}")
