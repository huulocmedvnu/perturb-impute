//! Pilot selection on panel measurements, several atlases, row weights and calibrated calls. Splits and evaluation genes as in eval.rs.
use crate::eval::*; use anyhow::Result; use faer::{Mat, Par, Side}; use rayon::prelude::*; use std::collections::{HashMap, HashSet}; use std::io::Write;
pub struct Raw { pub name: String, pub z: Vec<f32>, pub perts: Vec<String>, pub genes: Vec<String> }
pub struct Atlas { pub name: String, pub ss: Mat<f64>, pub sg: Mat<f64>, pub has: Vec<bool>, pub tr: f64 } // panel x panel, panel x reference genes
/// second moments of an atlas with the panel, over the reference genes
pub fn atlas(name: &str, z: &[f32], np: usize, genes: &[String], rg: &[String], panel: &[String], par: Par) -> Atlas {
    let gi: HashMap<&str, usize> = genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect(); let g = genes.len();
    // column lookups resolved once instead of once per entry
    let pi: Vec<Option<usize>> = panel.iter().map(|r| gi.get(r.as_str()).copied()).collect(); let ri: Vec<Option<usize>> = rg.iter().map(|r| gi.get(r.as_str()).copied()).collect();
    let at = |c: Option<usize>, i: usize| c.map_or(0., |j| z[i * g + j] as f64);
    // columns filled in parallel (column-major buffers)
    let fill = |ix: &[Option<usize>]| -> Mat<f64> { let mut v = vec![0f64; np * ix.len()]; v.par_chunks_mut(np.max(1)).zip(ix).for_each(|(c, &o)| for (i, x) in c.iter_mut().enumerate() { *x = at(o, i); }); faer::MatRef::from_column_major_slice(&v, np, ix.len()).to_owned() };
    // the reference-gene matrix is built and multiplied in blocks of 1024 columns (same products, a fraction of the memory)
    let s = fill(&pi); let n = np as f64; let mut ss = mul(s.transpose(), s.as_ref(), par); let mut sg = Mat::<f64>::zeros(panel.len(), rg.len()); let mut cs = vec![0f64; rg.len()];
    for c0 in (0..rg.len()).step_by(1024) { let c1 = (c0 + 1024).min(rg.len()); let f = fill(&ri[c0..c1]); let p = mul(s.transpose(), f.as_ref(), par); sg.subcols_mut(c0, c1 - c0).copy_from(&p);
        cs[c0..c1].par_iter_mut().enumerate().for_each(|(j, c)| *c = (0..np).map(|i| f[(i, j)].powi(2)).sum::<f64>() / n); } for c in ss.col_iter_mut() { for v in c.iter_mut() { *v /= n; } } for c in sg.col_iter_mut() { for v in c.iter_mut() { *v /= n; } }
    let has: Vec<bool> = rg.iter().map(|x| gi.contains_key(x.as_str())).collect();
    let tr = cs.iter().sum::<f64>() / has.iter().filter(|x| **x).count() as f64; // mean diagonal
    Atlas { name: name.into(), ss, sg, has, tr }
}
/// greedy choice of strong and mutually different panel profiles (pivoted orthogonalization)
fn diverse(x: &Mat<f64>, k: usize) -> Vec<usize> {
    let (n, p) = (x.nrows(), x.ncols()); let mut r: Vec<Vec<f64>> = (0..n).map(|i| (0..p).map(|j| x[(i, j)]).collect()).collect(); let mut used = vec![false; n]; let mut out = vec![];
    for _ in 0..k.min(n) { let nr: Vec<f64> = r.par_iter().zip(&used).map(|(v, u)| if *u { -1. } else { v.iter().map(|a| a * a).sum() }).collect(); let b = (0..n).max_by(|&i, &j| nr[i].total_cmp(&nr[j])).unwrap(); used[b] = true; out.push(b);
        // the unit noise of p genes shrinks the direction, so that a weak profile removes little from the others
        let d = r[b].clone(); let den = nr[b].max(1e-9) + p as f64; r.par_iter_mut().for_each(|v| { let c: f64 = v.iter().zip(&d).map(|(a, b)| a * b).sum::<f64>() / den; for (a, b) in v.iter_mut().zip(&d) { *a -= c * b; } }); } out
}
const L: [f64; 7] = [0., 0.1, 0.3, 0.5, 0.7, 0.9, 1.]; const A: [f64; 4] = [0.1, 0.3, 1., 3.];
#[allow(clippy::too_many_arguments)]
pub fn run(name: &str, t: &Prof, rg: &[String], raws: &[&Raw], panel: &[String], old: Option<(&[String], &Raw)>, kstr: &HashMap<String, f64>, reps: usize, par: Par, dir: &str, maxp: usize) -> Result<()> {
    // factorizations without an explicit setting run on the calling thread once the evaluation basis is fixed (see run_); restored on return
    let g0 = faer::get_global_parallelism(); let r = run_(name, t, rg, raws, panel, old, kstr, reps, par, dir, maxp); faer::set_global_parallelism(g0); r
}
#[allow(clippy::too_many_arguments)]
fn run_(name: &str, t: &Prof, rg: &[String], raws: &[&Raw], panel: &[String], old: Option<(&[String], &Raw)>, kstr: &HashMap<String, f64>, reps: usize, par: Par, dir: &str, maxp: usize) -> Result<()> {
    let excl = std::env::var("EXCL").is_ok();
    // one atlas at a time keeps a single dense copy in memory
    let build = |drop: &(dyn Fn(&str) -> bool + Sync)| -> Vec<Atlas> { raws.iter().map(|r| { let g = r.genes.len(); let keep: Vec<usize> = (0..r.perts.len()).filter(|&i| !drop(&r.perts[i])).collect(); if keep.len() == r.perts.len() { return atlas(&r.name, &r.z, keep.len(), &r.genes, rg, panel, par); } // nothing dropped: no copy
        let mut z = Vec::with_capacity(keep.len() * g); for &i in &keep { z.extend_from_slice(&r.z[i * g..(i + 1) * g]); } atlas(&r.name, &z, keep.len(), &r.genes, rg, panel, par) }).collect() };
    let ats0 = build(&|_| false);
    let t0 = std::time::Instant::now(); let gi: HashMap<&str, usize> = t.genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
    let rc: Vec<usize> = (0..rg.len()).filter(|&j| gi.contains_key(rg[j].as_str())).collect(); let g: Vec<&str> = rc.iter().map(|&j| rg[j].as_str()).collect(); let ng = g.len();
    let mut st = 11u64; let mut sel: Vec<usize> = (0..t.perts.len()).collect(); if sel.len() > maxp { shuffle(&mut sel, &mut st); sel.truncate(maxp); sel.sort(); }
    let lay = |k: usize| Mat::from_fn(sel.len(), ng, |i, j| t.layers[k][sel[i] * t.genes.len() + gi[g[j]]] as f64); let (a, b) = (lay(0), lay(1)); let perts: Vec<&str> = sel.iter().map(|&i| t.perts[i].as_str()).collect(); let n = perts.len();
    let pos: HashMap<&str, usize> = g.iter().enumerate().map(|(i, x)| (*x, i)).collect(); let pk: Vec<usize> = (0..panel.len()).filter(|&k| pos.contains_key(panel[k].as_str())).collect(); let sk: Vec<usize> = pk.iter().map(|&k| pos[panel[k].as_str()]).collect();
    // published design (K562 panel, K562 atlas, alpha 1): evaluation genes lie outside both panels
    let po: Option<(Vec<usize>, Atlas)> = old.map(|(op, kr)| { let pko: Vec<usize> = (0..op.len()).filter(|&k| pos.contains_key(op[k].as_str())).collect(); (pko, atlas("K562", &kr.z, kr.perts.len(), &kr.genes, rg, op, par)) });
    let sko: Vec<usize> = po.as_ref().map_or(vec![], |(pko, _)| pko.iter().map(|&k| pos[old.unwrap().0[k].as_str()]).collect());
    let inp: HashSet<usize> = sk.iter().chain(&sko).copied().collect(); let u: Vec<usize> = (0..ng).filter(|j| !inp.contains(j)).collect(); let vt = topk(&a, 10, par); let qg = Mat::from_fn(u.len(), 10, |i, j| vt[(u[i], j)]).qr().compute_thin_Q();
    // the evaluation basis above uses the default (multithreaded) QR, whose rounding differs from the single-threaded one; everything after it
    // (eigen, QR, Cholesky of panel-sized matrices, mostly inside parallel loops) runs on the calling thread
    faer::set_global_parallelism(Par::Seq);
    let (au, bu) = (cols(&a, &u), cols(&b, &u)); let (ra, rb) = (resid(&au, &qg), resid(&bu, &qg)); let half = corr_rows(&au, &bu); let second = corr_rows(&ra, &rb);
    let grp: HashMap<String, String> = std::env::var("GROUPS").ok().map(|f| std::fs::read_to_string(f).unwrap().lines().map(|l| { let x: Vec<&str> = l.split('\t').collect(); (x[0].to_string(), format!("g{}", x[1])) }).collect()).unwrap_or_default();
    let tok0 = |p: &str| -> Vec<String> { if name == "K562_CRISPRa" { p.split('_').filter(|x| *x != "control").map(String::from).collect() } else { vec![p.split('|').next().unwrap().to_string()] } }; let tok = |p: &str| -> Vec<String> { tok0(p).into_iter().map(|x| grp.get(&x).cloned().unwrap_or(x)).collect() };
    // bases: each atlas and their average, all with mean diagonal 1
    let mkb = |ats: &[Atlas]| -> Vec<(String, Mat<f64>, Mat<f64>)> { let mut bases: Vec<(String, Mat<f64>, Mat<f64>)> = ats.iter().map(|x| (x.name.clone(), Mat::from_fn(sk.len(), sk.len(), |i, j| x.ss[(pk[i], pk[j])] / x.tr), Mat::from_fn(sk.len(), u.len(), |i, j| x.sg[(pk[i], rc[u[j]])] / x.tr))).collect();
    // the plain mean stays positive semidefinite (a gene absent from an atlas contributes zero there)
    if ats.len() > 1 { let c = ats.len() as f64; let s = Mat::from_fn(sk.len(), sk.len(), |i, j| bases.iter().map(|x| x.1[(i, j)]).sum::<f64>() / c); let q = Mat::from_fn(sk.len(), u.len(), |i, j| bases.iter().map(|x| x.2[(i, j)]).sum::<f64>() / c); bases.push(("average".into(), s, q)); } bases };
    let bases0 = mkb(&ats0);
    // reference-matching baselines (no pilot): nearest atlas responses and sparse recovery
    let extra = std::env::var("EXTRA").is_ok(); let arows: Vec<Mat<f64>> = if extra { let nm: Vec<&str> = sk.iter().chain(&u).map(|&j| g[j]).collect(); crate::baseline::sample_rows(raws, &nm, 150) } else { vec![] };
    let dct = if std::env::var("NOBASE").is_ok() { None } else { let pn: Vec<&str> = sk.iter().map(|&j| g[j]).collect(); let en: Vec<&str> = u.iter().map(|&j| g[j]).collect(); Some(crate::baseline::dict(raws, &pn, &en)) };
    let mut f = std::fs::File::create(format!("{dir}/{name}.imp.tsv"))?; writeln!(f, "screen\trep\tn_pilot\tselection\tmodel\tbase\tlambda\talpha\trowweight\tn_resp\tpilot_resp\tspec_r\tratio\tp_vs_first\twin_vs_first\tcalls\tconf_opp\topp\tall_calls\tall_conf_opp\tall_opp\tde_recall\tde_opp\tp_vs_pub\twin_vs_pub\tde_conf_calls\tde_conf_opp\trep_conf_opp")?;
    let mut fp = std::fs::File::create(format!("{dir}/{name}.impperts.tsv"))?; writeln!(fp, "rep\tn_pilot\tselection\tmodel\tpert\tspec_r\tsecond_r")?; let dump = std::env::var("DUMP").ok(); let dnp: usize = std::env::var("NPILOT").ok().and_then(|v| v.parse().ok()).unwrap_or(100);
    // SHALLOW=p=prefix,...: the same cells sequenced to a fraction p of the reads (input half thinned), scored against the full-depth held-out half
    let shallow: Vec<(String, Mat<f64>)> = std::env::var("SHALLOW").ok().map(|v| v.split(',').map(|e| { let (p, pre) = e.split_once('=').unwrap(); let sh = load(pre, &format!("{pre}.z.f32")).unwrap(); let pi: HashMap<&str, usize> = sh.perts.iter().enumerate().map(|(i, x)| (x.as_str(), i)).collect(); let gj: HashMap<&str, usize> = sh.genes.iter().enumerate().map(|(i, x)| (x.as_str(), i)).collect(); let ns = sh.genes.len();
        (p.to_string(), Mat::from_fn(n, u.len(), |i, j| match (pi.get(perts[i]), gj.get(g[u[j]])) { (Some(&r), Some(&c)) => sh.layers[0][r * ns + c] as f64, _ => 0. })) }).collect()).unwrap_or_default();
    let qs: Vec<f64> = (0..qg.ncols()).map(|j| (0..qg.nrows()).map(|i| qg[(i, j)]).sum()).collect();
    for rep in 0..reps {
        let mut s = 100 + rep as u64; let mut gs: Vec<String> = perts.iter().flat_map(|p| tok(p)).collect::<HashSet<_>>().into_iter().collect(); gs.sort(); shuffle(&mut gs, &mut s); let tg: HashSet<String> = gs[..(gs.len() * 3 / 10).max(1)].iter().cloned().collect();
        let test: Vec<usize> = (0..n).filter(|&i| tok(perts[i]).iter().all(|x| tg.contains(x))).collect(); let mut pool: Vec<usize> = (0..n).filter(|&i| tok(perts[i]).iter().all(|x| !tg.contains(x))).collect(); shuffle(&mut pool, &mut s);
        let te: Vec<usize> = test.iter().copied().filter(|&i| half[i] >= 0.2).collect(); if te.len() < 5 { continue; }
        let bx; let bases: &Vec<(String, Mat<f64>, Mat<f64>)> = if excl { let ex = build(&|p: &str| tok(p).iter().any(|x| tg.contains(x))); bx = mkb(&ex); &bx } else { &bases0 };
        let bside: Vec<(Mat<f64>, Mat<f64>, Vec<f64>)> = bases.par_iter().map(|b| gene_side(&b.2, &qg, &qs)).collect();
        let teu: Vec<usize> = te.iter().map(|i| test.iter().position(|x| x == i).unwrap()).collect(); let (xa, xb, xr) = (rows(&au, &test), rows(&bu, &test), rows(&rb, &te)); let (xat, xbt) = (Tr::new(&xa), Tr::new(&xb)); let xs = cols(&rows(&a, &test), &sk); let sec: Vec<f64> = te.iter().map(|&i| second[i]).collect();
        // DUMP=dir: profiles of the test perturbations on the evaluation genes (replicates, predictions) for the downstream analyses, f32 row-major
        if let Some(dd) = &dump { std::fs::create_dir_all(dd)?; dumpm(&format!("{dd}/{name}.r{rep}.repA.f32"), &xa)?; dumpm(&format!("{dd}/{name}.r{rep}.repB.f32"), &xb)?;
            let mut h = std::fs::File::create(format!("{dd}/{name}.r{rep}.perts.tsv"))?; writeln!(h, "pert\treproducible")?; for &i in &test { writeln!(h, "{}\t{}", perts[i], (half[i] >= 0.2) as u8)?; }
            if rep == 0 { let mut h = std::fs::File::create(format!("{dd}/{name}.genes.tsv"))?; for &j in &u { writeln!(h, "{}", g[j])?; } } }
        let pubs: Option<Vec<f64>> = po.as_ref().map(|(pko, at)| { let ss = Mat::from_fn(pko.len(), pko.len(), |i, j| at.ss[(pko[i], pko[j])] / at.tr); let su = Mat::from_fn(pko.len(), u.len(), |i, j| at.sg[(pko[i], rc[u[j]])] / at.tr);
            let y = apply(ss, &su, 1., &cols(&rows(&a, &test), &sko), par); let sp = corr_rows(&resid(&rows(&y, &teu), &qg), &xr); let (tot, hit, opp, calls) = de_tr(&xat, &xbt, &y); let (cc, co, rc, ro, _) = de_sign_tr(&xat, &xbt, &y); let rat: Vec<f64> = sp.iter().zip(&sec).map(|(x, y)| x / y).collect();
            writeln!(f, "{name}\t{rep}\t0\tnone\tpublished\tK562\t1\t1\t0\t{}\t0\t{:.4}\t{:.4}\t\t\t\t\t\t\t\t\t{:.4}\t{:.4}\t\t\t{cc}\t{:.4}\t{:.4}", te.len(), med(&sp), med(&rat), hit as f64 / tot.max(1) as f64, opp as f64 / calls.max(1) as f64, co as f64 / cc.max(1) as f64, ro as f64 / rc.max(1) as f64).unwrap(); sp });
        let vsp = |sp: &[f64]| -> String { pubs.as_ref().map_or("\t".into(), |b0| { let d: Vec<f64> = sp.iter().zip(b0).map(|(x, y)| x - y).collect(); format!("{:.2e}\t{:.3}", wilcoxon(&d), d.iter().filter(|x| **x > 0.).count() as f64 / d.len() as f64) }) };
        for (p, sh) in &shallow { let y = rows(sh, &test); let sp = corr_rows(&resid(&rows(&y, &teu), &qg), &xr); let rat: Vec<f64> = sp.iter().zip(&sec).map(|(x, y)| x / y).collect(); let (tot, hit, opp, calls) = de_tr(&xat, &xbt, &y); let (cc, co, rc, ro, _) = de_sign_tr(&xat, &xbt, &y); let _ = rc;
            writeln!(f, "{name}\t{rep}\t0\tnone\tshallow\t{p}\t1\t0\t0\t{}\t0\t{:.4}\t{:.4}\t\t\t\t\t\t\t\t\t{:.4}\t{:.4}\t{}\t{cc}\t{:.4}\t{:.4}", te.len(), med(&sp), med(&rat), hit as f64 / tot.max(1) as f64, opp as f64 / calls.max(1) as f64, vsp(&sp), co as f64 / cc.max(1) as f64, ro as f64 / rc.max(1) as f64)?; }
        if std::env::var("ONLY_SHALLOW").is_ok() { f.flush()?; continue; }
        if let Some(d) = &dct { let lb = bases.len() - 1; for (bn, y) in [("knn_atlas", crate::baseline::knn(d, &xs, 20)), ("sparse_atlas", crate::baseline::omp(d, &xs, 10)), ("atlas_nopilot", apply(bases[lb].1.clone(), &bases[lb].2, 0.1, &xs, par))] {
            if let (Some(dd), "atlas_nopilot") = (&dump, bn) { dumpm(&format!("{dd}/{name}.r{rep}.ref.f32"), &y)?; }
            let sp = corr_rows(&resid(&rows(&y, &teu), &qg), &xr); let rat: Vec<f64> = sp.iter().zip(&sec).map(|(x, y)| x / y).collect(); let (tot, hit, opp, calls) = de_tr(&xat, &xbt, &y); let (cc, co, rc, ro, _) = de_sign_tr(&xat, &xbt, &y); let _ = rc;
            writeln!(f, "{name}\t{rep}\t0\tnone\t{bn}\tatlas\t1\t0\t0\t{}\t0\t{:.4}\t{:.4}\t\t\t\t\t\t\t\t\t{:.4}\t{:.4}\t{}\t{cc}\t{:.4}\t{:.4}", te.len(), med(&sp), med(&rat), hit as f64 / tot.max(1) as f64, opp as f64 / calls.max(1) as f64, vsp(&sp), co as f64 / cc.max(1) as f64, ro as f64 / rc.max(1) as f64)?; } }
        let pp = cols(&rows(&a, &pool), &sk); let mut kr: Vec<usize> = (0..pool.len()).collect(); kr.sort_by(|&x, &y| { let h = |i: usize| tok0(perts[pool[i]]).iter().map(|q| kstr.get(q).copied().unwrap_or(0.)).fold(0f64, f64::max); h(y).total_cmp(&h(x)) });
        let dv = diverse(&pp, 400); let mut st: Vec<(f64, usize)> = (0..pool.len()).map(|i| ((0..sk.len()).map(|j| pp[(i, j)].powi(2)).sum::<f64>(), i)).collect(); st.sort_by(|x, y| y.0.total_cmp(&x.0));
        let orders: Vec<(&str, Vec<usize>)> = vec![("random", (0..pool.len()).collect()), ("k562_strength", kr), ("panel_strength", st.into_iter().map(|x| x.1).collect()), ("panel_diverse", dv)];
        for np in [25, 50, 100, 200, 400] { if std::env::var("NPILOT").map_or(false, |v| v != np.to_string()) { continue; } if np > pool.len() { continue; } let mut first: Option<Vec<f64>> = None;
            for (sn, ord) in &orders { let pl: Vec<usize> = ord[..np].iter().map(|&i| pool[i]).collect(); let pr = pl.iter().filter(|&&i| half[i] >= 0.2).count();
                let full = Mat::from_fn(np, ng, |i, j| (a[(pl[i], j)] + b[(pl[i], j)]) / 2f64.sqrt()); let sq: Vec<f64> = (0..np).map(|i| (0..ng).map(|j| full[(i, j)].powi(2)).sum::<f64>() / ng as f64).collect(); let ms = med(&sq);
                let (pas, pbu) = (cols(&rows(&a, &pl), &sk), rows(&bu, &pl)); let pu = resid(&pbu, &qg);
                let folds: Vec<usize> = { let mut k: Vec<String> = pl.iter().map(|&i| tok(perts[i])[0].clone()).collect::<HashSet<_>>().into_iter().collect(); k.sort(); let m: HashMap<String, usize> = k.into_iter().enumerate().map(|(i, x)| (x, i % 5)).collect(); pl.iter().map(|&i| m[&tok(perts[i])[0]]).collect() };
                let wts = |w: usize| -> Vec<f64> { sq.iter().map(|x| if w == 0 { 1. } else { (ms / x).min(1.) }).collect() };
                let block = |r: &[usize], w: usize| { let wt = wts(w); let m = r.iter().map(|&i| wt[i]).sum::<f64>(); let x = Mat::from_fn(r.len(), sk.len(), |i, j| full[(r[i], sk[j])] * (wt[r[i]] / m).sqrt()); let y = Mat::from_fn(r.len(), u.len(), |i, j| full[(r[i], u[j])] * (wt[r[i]] / m).sqrt()); let tp = r.iter().map(|&i| wt[i] * sq[i]).sum::<f64>() / m; (mul(x.transpose(), x.as_ref(), Par::Seq), mul(x.transpose(), y.as_ref(), Par::Seq), tp) };
                let comb = |bl: &(Mat<f64>, Mat<f64>, f64), bs: usize, l: f64| { let (p, q, tp) = bl; let (x, h) = (l * tp, 1. - l); (Mat::from_fn(p.nrows(), p.nrows(), |i, j| x * bases[bs].1[(i, j)] + h * p[(i, j)]), Mat::from_fn(q.nrows(), q.ncols(), |i, j| x * bases[bs].2[(i, j)] + h * q[(i, j)])) };
                let tr: Vec<Vec<usize>> = (0..5).map(|d| (0..np).filter(|&i| folds[i] != d).collect()).collect(); let ho: Vec<Vec<usize>> = (0..5).map(|d| (0..np).filter(|&i| folds[i] == d).collect()).collect();
                let bl: Vec<(Mat<f64>, Mat<f64>, f64)> = (0..10).into_par_iter().map(|k| block(&tr[k % 5], k / 5)).collect();
                // settings: (row weight, base, lambda); lambda = 0 is shared by the bases
                let set: Vec<(usize, usize, f64)> = (0..2).flat_map(|w| (0..bases.len()).flat_map(move |bs| L.iter().filter(move |&&l| (bs == 0 || l > 0.) && (w == 0 || l < 1.)).map(move |&l| (w, bs, l)))).collect();
                let jobs: Vec<(usize, usize)> = (0..set.len()).flat_map(|k| (0..5).map(move |d| (k, d))).collect();
                // products over the genes are linear in lambda: computed once per base, block and fold, then combined for each setting
                let hxd: Vec<Mat<f64>> = (0..5).map(|d| rows(&pas, &ho[d])).collect(); let hyd: Vec<Mat<f64>> = (0..5).map(|d| rows(&pu, &ho[d])).collect();
                let ysd: Vec<Vec<(f64, f64)>> = hyd.iter().map(|h| (0..h.nrows()).map(|i| { let (mut s, mut q) = (0., 0.); for j in 0..h.ncols() { s += h[(i, j)]; q += h[(i, j)].powi(2); } (s, q) }).collect()).collect();
                // the pilot block of a fold is Q = X^T D Y over its training rows (D: row weights), so products of Q over the genes
                // reduce to products of the pilot rows: Y P Y^T, Y P 1, Y H^T, B P Y^T and B H^T, computed once
                let (xf, yf) = (cols(&full, &sk), cols(&full, &u)); let yq = mul(yf.as_ref(), qg.as_ref(), Par::Seq);
                let (yp, yh) = rayon::join(|| { let mut x = mul(yf.as_ref(), yf.transpose(), par); x -= &mul(yq.as_ref(), yq.transpose(), Par::Seq); x }, || mul(yf.as_ref(), pu.transpose(), par));
                let y1: Vec<f64> = (0..np).map(|i| (0..u.len()).map(|j| yf[(i, j)]).sum::<f64>() - (0..qs.len()).map(|j| yq[(i, j)] * qs[j]).sum::<f64>()).collect();
                let bpy: Vec<(Mat<f64>, Mat<f64>)> = (0..bases.len()).into_par_iter().map(|bs| { let mut x = mul(bases[bs].2.as_ref(), yf.transpose(), Par::Seq); x -= &mul(bside[bs].0.as_ref(), yq.transpose(), Par::Seq); (x, mul(bases[bs].2.as_ref(), pu.transpose(), Par::Seq)) }).collect();
                let dx: Vec<Mat<f64>> = (0..10).map(|wd| { let wt = wts(wd / 5); let r = &tr[wd % 5]; let m = r.iter().map(|&i| wt[i]).sum::<f64>(); Mat::from_fn(r.len(), sk.len(), |i, j| xf[(r[i], j)] * (wt[r[i]] / m)) }).collect();
                let qside: Vec<(Mat<f64>, Vec<f64>, Mat<f64>)> = (0..10).into_par_iter().map(|wd| { let (r, h) = (&tr[wd % 5], &ho[wd % 5]); let x = &dx[wd];
                    let qpq = mul(x.transpose(), mul(Mat::from_fn(r.len(), r.len(), |i, j| yp[(r[i], r[j])]).as_ref(), x.as_ref(), Par::Seq).as_ref(), Par::Seq);
                    let q1: Vec<f64> = (0..x.ncols()).map(|c| (0..r.len()).map(|i| x[(i, c)] * y1[r[i]]).sum::<f64>()).collect();
                    (qpq, q1, mul(x.transpose(), Mat::from_fn(r.len(), h.len(), |i, j| yh[(r[i], h[j])]).as_ref(), Par::Seq)) }).collect();
                let bhy: Vec<Mat<f64>> = (0..bases.len() * 5).map(|i| { let (b, h) = (&bpy[i / 5].1, &ho[i % 5]); Mat::from_fn(b.nrows(), h.len(), |r, j| b[(r, h[j])]) }).collect();
                let bpq: Vec<Mat<f64>> = (0..bases.len() * 10).into_par_iter().map(|i| { let (bs, wd) = (i / 10, i % 10); let (b, r) = (&bpy[bs].0, &tr[wd % 5]); let x = mul(Mat::from_fn(b.nrows(), r.len(), |a, j| b[(a, r[j])]).as_ref(), dx[wd].as_ref(), Par::Seq); let mut t = x.transpose().to_owned(); t += &x; t }).collect(); // B P Q^T + Q P B^T
                let parts: Vec<Vec<f64>> = jobs.par_iter().map(|&(k, d)| { if ho[d].is_empty() { return vec![0.; 4]; } let (w, bs, l) = set[k]; let wd = w * 5 + d; let (p, _, tp) = &bl[wd]; let (x, h) = (l * tp, 1. - l); let kp = p.nrows();
                    let c = Mat::from_fn(kp, kp, |i, j| x * bases[bs].1[(i, j)] + h * p[(i, j)]); let (bp, qp, cr, by, qy) = (&bside[bs].1, &qside[wd].0, &bpq[bs * 10 + wd], &bhy[bs * 5 + d], &qside[wd].2);
                    let gg = Mat::from_fn(kp, kp, |i, j| x * x * bp[(i, j)] + x * h * cr[(i, j)] + h * h * qp[(i, j)]); let gy = Mat::from_fn(kp, by.ncols(), |i, j| x * by[(i, j)] + h * qy[(i, j)]);
                    let g1: Vec<f64> = (0..kp).map(|i| x * bside[bs].2[i] + h * qside[wd].1[i]).collect(); path_g(&c, &gg, &gy, &g1, u.len() as f64, &A, &hxd[d], &ysd[d]) }).collect();
                let mut sc = vec![[0f64; 4]; set.len()]; for (x, v) in jobs.iter().zip(&parts) { for k in 0..4 { sc[x.0][k] += v[k]; } }
                let choose = |ok: &dyn Fn(usize, usize, f64) -> bool| { let mut best = (f64::MIN, 0, 0); for (i, &(w, bs, l)) in set.iter().enumerate() { if ok(w, bs, l) { for k in 0..4 { if sc[i][k] > best.0 { best = (sc[i][k], i, k); } } } } (best.1, best.2) };
                let all: Vec<usize> = (0..np).collect(); let fb = { let (x, y) = rayon::join(|| block(&all, 0), || block(&all, 1)); [x, y] }; let last = bases.len() - 1;
                let mods: Vec<(&str, (usize, usize))> = vec![("atlas_k562", choose(&|w, b, l| w == 0 && b == 0 && l == 1.)), ("pilot_only", choose(&|w, _, l| w == 0 && l == 0.)), ("k562_pilot", choose(&|w, b, _| w == 0 && b == 0)), ("k562_pilot_rw", choose(&|_, b, _| b == 0)), ("average_pilot", choose(&|w, b, l| w == 0 && (b == last || l == 0.))), ("multi", choose(&|w, _, _| w == 0)), ("multi_rw", choose(&|_, _, _| true)), ("multi_atlas_only", choose(&|w, _, l| w == 0 && l == 1.))];
                // the chosen models are fitted and scored in parallel (prediction, specific correlation, calibrated calls, DE checks); rows are written in order below
                let res: Vec<(Mat<f64>, Vec<f64>, String, (usize, usize, usize, usize), (usize, usize, usize, usize, usize))> = mods.par_iter().map(|&(mn, (si, k))| { let (w, bs, l) = set[si]; let (c, q) = comb(&fb[w], bs, l); let y = apply(c, &q, A[k], &xs, par); let sp = corr_rows(&resid(&rows(&y, &teu), &qg), &xr);
                    // calibrated calls: out-of-fold predictions give the reliability of every gene and the threshold with at most 5% opposite signs among confirmed pilot calls
                    let mut cal = String::from("\t\t\t\t\t"); if mn == "k562_pilot" || mn == "multi" { let oof: Vec<Mat<f64>> = (0..5).into_par_iter().map(|d| { let (c, q) = comb(&bl[w * 5 + d], bs, l); if ho[d].is_empty() { Mat::zeros(0, u.len()) } else { apply(c, &q, A[k], &rows(&pas, &ho[d]), par) } }).collect();
                        let ord: Vec<usize> = ho.iter().flatten().copied().collect(); let mut o = Mat::<f64>::zeros(ord.len(), u.len()); let mut r0 = 0; for m in &oof { for j in 0..u.len() { for i in 0..m.nrows() { o[(r0 + i, j)] = m[(i, j)]; } } r0 += m.nrows(); } let tb = rows(&pbu, &ord);
                        let rel: Vec<f64> = (0..u.len()).map(|j| { let (mut xy, mut xx, mut yy) = (0., 0., 0.); for i in 0..ord.len() { xy += o[(i, j)] * tb[(i, j)]; xx += o[(i, j)].powi(2); yy += tb[(i, j)].powi(2); } (xy / (xx * yy).sqrt().max(1e-12)).max(0.) }).collect();
                        let (ot, tbt) = (o.transpose().to_owned(), tb.transpose().to_owned()); let mut v: Vec<(f64, bool)> = vec![]; for i in 0..ord.len() { for j in 0..u.len() { if tbt[(j, i)].abs() > 3. { let q = ot[(j, i)].abs() * rel[j]; if q > 0. { v.push((q, ot[(j, i)] * tbt[(j, i)] < 0.)); } } } } v.sort_by(|x, y| y.0.total_cmp(&x.0)); let (mut op, mut th) = (0, f64::INFINITY); for (i, x) in v.iter().enumerate() { if x.1 { op += 1; } if i >= 20 && op as f64 <= 0.05 * (i + 1) as f64 { th = x.0; } }
                        let cnt = |sel: &dyn Fn(usize, usize) -> bool| { let (mut c, mut o, mut cc, mut co) = (0, 0, 0, 0); for j in 0..u.len() { for i in 0..test.len() { if sel(i, j) { c += 1; let opp = y[(i, j)] * xb[(i, j)] <= 0.; if opp { o += 1; } if xb[(i, j)].abs() > 3. { cc += 1; if opp { co += 1; } } } } } (c, co as f64 / cc.max(1) as f64, o as f64 / c.max(1) as f64) };
                        let r1 = cnt(&|i, j| y[(i, j)].abs() * rel[j] >= th); let mut yy: Vec<f64> = (0..u.len()).flat_map(|j| (0..test.len()).map(move |i| (i, j))).map(|(i, j)| y[(i, j)].abs()).collect(); let kk = r1.0.max(1).min(yy.len()); yy.select_nth_unstable_by(kk - 1, |a, b| b.total_cmp(a)); let th0 = yy[kk - 1]; let r2 = cnt(&|i, j| y[(i, j)].abs() >= th0);
                        cal = format!("{}\t{:.4}\t{:.4}\t{}\t{:.4}\t{:.4}", r1.0, r1.1, r1.2, r2.0, r2.1, r2.2); }
                    let (dd, ds) = (de_tr(&xat, &xbt, &y), de_sign_tr(&xat, &xbt, &y)); (y, sp, cal, dd, ds) }).collect();
                for ((mn, (si, k)), (y, sp, cal, dd, ds)) in mods.into_iter().zip(res) { let (w, bs, l) = set[si]; let rat: Vec<f64> = sp.iter().zip(&sec).map(|(x, y)| x / y).collect();
                    let (mut p, mut win) = (f64::NAN, f64::NAN); if sn == &"random" && mn == "k562_pilot" { first = Some(sp.clone()); } else if let Some(b0) = &first { let d: Vec<f64> = sp.iter().zip(b0).map(|(x, y)| x - y).collect(); p = wilcoxon(&d); win = d.iter().filter(|x| **x > 0.).count() as f64 / d.len() as f64; }
                    if extra && np <= 100 && mn == "multi" && *sn == "panel_strength" {
                        let mut oofm = Mat::<f64>::zeros(np, u.len()); let oo: Vec<Option<Mat<f64>>> = (0..5).into_par_iter().map(|d| if ho[d].is_empty() { None } else { let (c, q) = comb(&bl[w * 5 + d], bs, l); Some(apply(c, &q, A[k], &rows(&pas, &ho[d]), par)) }).collect();
                        for d in 0..5 { let Some(o) = &oo[d] else { continue }; for (a2, &i) in ho[d].iter().enumerate() { for j in 0..u.len() { oofm[(i, j)] = o[(a2, j)]; } } }
                        let rr = Mat::from_fn(np, u.len(), |i, j| full[(i, u[j])] - oofm[(i, j)]); let cr = crate::nonlin::kernel_resid(&pas, &rr, &folds, &xs); let yk = Mat::from_fn(y.nrows(), y.ncols(), |i, j| y[(i, j)] + cr[(i, j)]);
                        let fm = Mat::from_fn(np, sk.len() + u.len(), |i, j| if j < sk.len() { full[(i, sk[j])] } else { full[(i, u[j - sk.len()])] });
                        let ms = (0..np).map(|i| (0..fm.ncols()).map(|j| fm[(i, j)].powi(2)).sum::<f64>()).sum::<f64>() / (np * fm.ncols()) as f64;
                        let mut blocks = vec![fm.clone()]; for ar in &arows { let ma = (0..ar.nrows()).map(|i| (0..ar.ncols()).map(|j| ar[(i, j)].powi(2)).sum::<f64>()).sum::<f64>() / (ar.nrows() * ar.ncols()).max(1) as f64; let sc = (ms / ma.max(1e-12)).sqrt(); blocks.push(Mat::from_fn(ar.nrows(), ar.ncols(), |i, j| ar[(i, j)] * sc)); }
                        let nt: usize = blocks.iter().map(|b| b.nrows()).sum(); let mut fa = Mat::<f64>::zeros(nt, fm.ncols()); let mut o = 0; for b in &blocks { for i in 0..b.nrows() { for j in 0..b.ncols() { fa[(o + i, j)] = b[(i, j)]; } } o += b.nrows(); }
                        // the two completions are independent
                        let (ys, ya) = rayon::join(|| crate::nonlin::softimpute(&fm, &xs, sk.len(), par), || crate::nonlin::softimpute(&fa, &xs, sk.len(), par));
                        for (en, ye) in [("multi_kernel", yk), ("softimpute", ys), ("softimpute_atlas", ya)] { if let (Some(d0), true) = (&dump, np == dnp && en == "softimpute") { dumpm(&format!("{d0}/{name}.r{rep}.mc.f32"), &ye)?; } let sp = corr_rows(&resid(&rows(&ye, &teu), &qg), &xr); let rat: Vec<f64> = sp.iter().zip(&sec).map(|(x, y)| x / y).collect(); let (tot, hit, opp, calls) = de_tr(&xat, &xbt, &ye); let (cc, co, rc, ro, _) = de_sign_tr(&xat, &xbt, &ye);
                            writeln!(f, "{name}\t{rep}\t{np}\t{sn}\t{en}\t-\t-\t-\t-\t{}\t{pr}\t{:.4}\t{:.4}\t\t\t\t\t\t\t\t\t{:.4}\t{:.4}\t{}\t{cc}\t{:.4}\t{:.4}", te.len(), med(&sp), med(&rat), hit as f64 / tot.max(1) as f64, opp as f64 / calls.max(1) as f64, vsp(&sp), co as f64 / cc.max(1) as f64, ro as f64 / rc.max(1) as f64)?; } }
                    if let Some(d0) = &dump { if np == dnp && mn == "multi" && *sn == "panel_strength" { dumpm(&format!("{d0}/{name}.r{rep}.method.f32"), &y)?; } }
                    let ((tot, hit, opp, calls), (cc, co, rc, ro, _)) = (dd, ds); writeln!(f, "{name}\t{rep}\t{np}\t{sn}\t{mn}\t{}\t{l}\t{}\t{w}\t{}\t{pr}\t{:.4}\t{:.4}\t{p:.2e}\t{win:.3}\t{cal}\t{:.4}\t{:.4}\t{}\t{cc}\t{:.4}\t{:.4}", bases[bs].0, A[k], te.len(), med(&sp), med(&rat), hit as f64 / tot.max(1) as f64, opp as f64 / calls.max(1) as f64, vsp(&sp), co as f64 / cc.max(1) as f64, ro as f64 / rc.max(1) as f64)?;
                    for (k, &i) in te.iter().enumerate() { writeln!(fp, "{rep}\t{np}\t{sn}\t{mn}\t{}\t{:.5}\t{:.5}", perts[i], sp[k], sec[k])?; } }
                f.flush()?; } }
        eprintln!("{name} rep {rep} {:.0}s", t0.elapsed().as_secs_f64()); } let _ = Side::Lower; Ok(())
}

/// raw little-endian f32, row-major
fn dumpm(p: &str, m: &Mat<f64>) -> Result<()> { let mut b = Vec::with_capacity(m.nrows() * m.ncols() * 4); for i in 0..m.nrows() { for j in 0..m.ncols() { b.extend_from_slice(&(m[(i, j)] as f32).to_le_bytes()); } } std::fs::write(p, b)?; Ok(()) }
