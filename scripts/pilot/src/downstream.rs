//! Downstream analyses on predicted profiles, each compared with the same analysis on the held-out replicate B.
//! Inputs: the DUMP directory of `improve` (per screen and split: replicates A and B and the predictions of the
//! proposed method, the reference covariance alone and matrix completion, rows = test perturbations, columns =
//! evaluation genes) and gene set libraries in Enrichr GMT format.
//! 1. complexes: pairwise profile correlation separates perturbations of genes in a shared CORUM complex (AUROC),
//!    with permuted complex labels as negative control, and agreement of the pairwise similarity matrices.
//! 2. enrichment: parametric gene set enrichment (PAGE z-score) per perturbation and gene set (Hallmark, GO BP),
//!    recall, precision and sign discordance of significant sets against replicate B, with gene-shuffled sets as null.
//! 3. regulators: for every evaluation gene, rank correlation of its response across test perturbations, and for
//!    pre-specified marker genes the overlap of the 20 strongest regulators. Pre-specified pathways in patient cohorts.
use anyhow::Result;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::Write;

pub const KINDS: [&str; 4] = ["method", "ref", "mc", "repA"];
const MARKERS: [&str; 24] = ["IL2", "IFNG", "TNF", "IL2RA", "CD69", "CTLA4", "GZMB", "IL4", "IL13", "IL17A", "IL21", "CSF2", "LTA", "IRF4",
    "IL3", "IL5", "IL10", "CCL3", "CCL4", "XCL1", "FOXP3", "TBX21", "GATA3", "RORC"];
const PATHWAYS: [&str; 6] = ["Interferon Gamma Response", "Interferon Alpha Response", "E2F Targets", "G2-M Checkpoint",
    "TNF-alpha Signaling via NF-kB", "IL-2/STAT5 Signaling"];

struct Prof { n: usize, g: usize, v: Vec<f32> }
impl Prof {
    fn row(&self, i: usize) -> &[f32] { &self.v[i * self.g..(i + 1) * self.g] }
    fn at(&self, i: usize, j: usize) -> f64 { self.v[i * self.g + j] as f64 }
}

fn load(p: &str, n: usize, g: usize) -> Option<Prof> {
    let b = std::fs::read(p).ok()?;
    if b.len() != n * g * 4 { return None; }
    Some(Prof { n, g, v: b.chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect() })
}

fn gmt(p: &str) -> Result<Vec<(String, Vec<String>)>> {
    Ok(std::fs::read_to_string(p)?.lines().filter_map(|l| {
        let mut it = l.split('\t'); let name = it.next()?.to_string();
        let genes: Vec<String> = it.filter(|x| !x.is_empty()).map(|x| x.split(',').next().unwrap().to_string()).collect();
        Some((name, genes)) }).collect())
}

/// rows standardised to mean 0 and unit norm, so that a dot product is a Pearson correlation
fn unit_rows(p: &Prof, rows: &[usize]) -> Vec<Vec<f64>> {
    rows.par_iter().map(|&i| { let r = p.row(i); let m = r.iter().map(|&x| x as f64).sum::<f64>() / r.len() as f64;
        let mut v: Vec<f64> = r.iter().map(|&x| x as f64 - m).collect(); let s = v.iter().map(|x| x * x).sum::<f64>().sqrt().max(1e-12);
        v.iter_mut().for_each(|x| *x /= s); v }).collect()
}

fn pair_corr(u: &[Vec<f64>]) -> Vec<f64> {
    let n = u.len();
    (0..n).into_par_iter().flat_map_iter(|i| { let ui = &u[i]; (i + 1..n).map(move |j| ui.iter().zip(&u[j]).map(|(a, b)| a * b).sum::<f64>()) }).collect()
}

fn pearson(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64; if x.len() < 3 { return f64::NAN; }
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let (mut a, mut b, mut c) = (0., 0., 0.); for (p, q) in x.iter().zip(y) { a += (p - mx) * (q - my); b += (p - mx).powi(2); c += (q - my).powi(2); }
    a / (b * c).sqrt().max(1e-300)
}

fn ranks(x: &[f64]) -> Vec<f64> {
    let mut o: Vec<usize> = (0..x.len()).collect(); o.sort_by(|&a, &b| x[a].total_cmp(&x[b]));
    let mut r = vec![0f64; x.len()]; let mut i = 0;
    while i < o.len() { let mut j = i; while j + 1 < o.len() && x[o[j + 1]] == x[o[i]] { j += 1; } let v = (i + j) as f64 / 2.; for k in i..=j { r[o[k]] = v; } i = j + 1; }
    r
}

fn spearman(x: &[f64], y: &[f64]) -> f64 { pearson(&ranks(x), &ranks(y)) }

/// AUROC of scores for positives against negatives (Mann-Whitney), ties counted half
fn auroc(s: &[f64], lab: &[bool]) -> f64 {
    let r = ranks(s); let np = lab.iter().filter(|&&x| x).count() as f64; let nn = lab.len() as f64 - np;
    if np == 0. || nn == 0. { return f64::NAN; }
    let sp: f64 = r.iter().zip(lab).filter(|x| *x.1).map(|x| *x.0 + 1.).sum();
    (sp - np * (np + 1.) / 2.) / (np * nn)
}

fn target(p: &str) -> Option<String> {
    let t: Vec<&str> = p.split('|').next()?.split('_').filter(|x| *x != "control" && !x.is_empty()).collect();
    if t.len() == 1 { Some(t[0].to_string()) } else { None }
}

/// PAGE z-score of every gene set for one profile: (set mean - profile mean) sqrt(m) / profile sd
fn page(r: &[f32], sets: &[Vec<usize>]) -> Vec<f64> {
    let n = r.len() as f64; let m = r.iter().map(|&x| x as f64).sum::<f64>() / n;
    let sd = (r.iter().map(|&x| (x as f64 - m).powi(2)).sum::<f64>() / (n - 1.)).sqrt().max(1e-12);
    sets.iter().map(|s| { let k = s.len() as f64; (s.iter().map(|&j| r[j] as f64).sum::<f64>() / k - m) * k.sqrt() / sd }).collect()
}

fn lcg(s: &mut u64) -> u64 { *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); *s >> 33 }
fn shuffle<T>(v: &mut [T], s: &mut u64) { for i in (1..v.len()).rev() { let j = (lcg(s) % (i as u64 + 1)) as usize; v.swap(i, j); } }

pub fn run(dump: &str, gsdir: &str, out: &str, screens: &[String]) -> Result<()> {
    let corum = gmt(&format!("{gsdir}/CORUM.gmt"))?;
    let hall = gmt(&format!("{gsdir}/MSigDB_Hallmark_2020.gmt"))?;
    let gobp = gmt(&format!("{gsdir}/GO_Biological_Process_2023.gmt"))?;
    std::fs::create_dir_all(out)?;
    let mut fc = std::fs::File::create(format!("{out}/complex.tsv"))?;
    writeln!(fc, "screen\trep\tkind\tn_perts\tn_pos\tn_neg\tauroc\tauroc_meas\tauroc_perm\tsim_corr")?;
    let mut fe = std::fs::File::create(format!("{out}/enrich.tsv"))?;
    writeln!(fe, "screen\trep\tkind\tlibrary\tn_sets\tn_perts\tsig_meas\tsig_pred\trecall\tprecision\tdiscord\tz_corr\tnull_rate_pred\tnull_rate_meas\tprecision_matched")?;
    let mut fg = std::fs::File::create(format!("{out}/genes.tsv"))?;
    writeln!(fg, "screen\trep\tkind\tgene\tspearman\ttop20_overlap")?;
    let mut fw = std::fs::File::create(format!("{out}/pathways.tsv"))?;
    writeln!(fw, "screen\trep\tkind\tpathway\tn_profiles\tmean_z_pred\tmean_z_meas\tcorr\tsign_agree")?;
    for sc in screens {
        let gp = format!("{dump}/{sc}.genes.tsv"); let Ok(gt) = std::fs::read_to_string(&gp) else { eprintln!("{sc}: no dump"); continue };
        let genes: Vec<String> = gt.lines().map(String::from).collect(); let ng = genes.len();
        let gi: HashMap<&str, usize> = genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
        // gene sets restricted to the evaluation genes, 15 to 500 genes
        let restrict = |lib: &[(String, Vec<String>)]| -> (Vec<String>, Vec<Vec<usize>>) { let mut n = vec![]; let mut s = vec![];
            for (name, g) in lib { let x: Vec<usize> = g.iter().filter_map(|y| gi.get(y.as_str()).copied()).collect::<HashSet<_>>().into_iter().collect(); if x.len() >= 15 && x.len() <= 500 { n.push(name.clone()); s.push(x); } } (n, s) };
        let libs: Vec<(&str, Vec<String>, Vec<Vec<usize>>)> = [("hallmark", &hall), ("gobp", &gobp)].iter().map(|(l, lib)| { let (n, s) = restrict(lib); (*l, n, s) }).collect();
        // gene-shuffled sets (same sizes, permuted gene labels) as null
        let mut seed = 7u64; let mut perm: Vec<usize> = (0..ng).collect(); shuffle(&mut perm, &mut seed);
        let crispr = !sc.starts_with("drug_") && sc != "luoma" && sc != "feline";
        // complexes: gene -> complex ids (2 to 50 members)
        let mut g2c: HashMap<String, Vec<usize>> = HashMap::new();
        for (k, (_, g)) in corum.iter().enumerate() { if g.len() >= 2 && g.len() <= 50 { for x in g { g2c.entry(x.clone()).or_default().push(k); } } }
        for rep in 0.. {
            let pp = format!("{dump}/{sc}.r{rep}.perts.tsv"); let Ok(pt) = std::fs::read_to_string(&pp) else { if rep > 12 { break } else { continue } };
            let rows: Vec<(String, bool)> = pt.lines().skip(1).map(|l| { let x: Vec<&str> = l.split('\t').collect(); (x[0].to_string(), x[1] == "1") }).collect();
            let n = rows.len(); let rp: Vec<usize> = (0..n).filter(|&i| rows[i].1).collect();
            let Some(b) = load(&format!("{dump}/{sc}.r{rep}.repB.f32"), n, ng) else { continue };
            let preds: Vec<(&str, Prof)> = KINDS.iter().filter_map(|k| load(&format!("{dump}/{sc}.r{rep}.{k}.f32"), n, ng).map(|p| (*k, p))).collect();
            // 1. complexes
            if crispr {
                let tg: Vec<Option<String>> = rp.iter().map(|&i| target(&rows[i].0).filter(|t| g2c.contains_key(t))).collect();
                let keep: Vec<usize> = (0..rp.len()).filter(|&k| tg[k].is_some()).collect();
                if keep.len() >= 10 {
                    let kr: Vec<usize> = keep.iter().map(|&k| rp[k]).collect(); let kt: Vec<&String> = keep.iter().map(|&k| tg[k].as_ref().unwrap()).collect();
                    let share = |a: &str, b: &str, m: &HashMap<String, Vec<usize>>| a != b && m[a].iter().any(|c| m[b].contains(c));
                    let mut pi = vec![]; let mut lab = vec![]; let mut idx = 0usize;
                    for i in 0..kr.len() { for j in i + 1..kr.len() { if kt[i] != kt[j] { pi.push(idx); lab.push(share(kt[i], kt[j], &g2c)); } idx += 1; } }
                    let sb: Vec<f64> = { let s = pair_corr(&unit_rows(&b, &kr)); pi.iter().map(|&k| s[k]).collect() };
                    let ab = auroc(&sb, &lab); let npos = lab.iter().filter(|&&x| x).count();
                    // permuted labels: complex memberships reassigned among the targets present
                    let uniq: Vec<String> = kt.iter().map(|s| (*s).clone()).collect::<HashSet<_>>().into_iter().collect::<Vec<_>>();
                    let perm_lab: Vec<Vec<bool>> = (0..20u64).map(|r| { let mut s = 11 + r; let mut sh = uniq.clone(); shuffle(&mut sh, &mut s);
                        let mp: HashMap<String, Vec<usize>> = uniq.iter().zip(&sh).map(|(a, b)| (a.clone(), g2c[b].clone())).collect();
                        let mut l = vec![]; for i in 0..kr.len() { for j in i + 1..kr.len() { if kt[i] != kt[j] { l.push(share(kt[i], kt[j], &mp)); } } } l }).collect();
                    for (k, p) in &preds {
                        let s: Vec<f64> = { let s = pair_corr(&unit_rows(p, &kr)); pi.iter().map(|&x| s[x]).collect() };
                        let ap = perm_lab.iter().map(|l| auroc(&s, l)).filter(|x| x.is_finite()).sum::<f64>() / 20.;
                        writeln!(fc, "{sc}\t{rep}\t{k}\t{}\t{npos}\t{}\t{:.4}\t{ab:.4}\t{ap:.4}\t{:.4}", kr.len(), lab.len() - npos, auroc(&s, &lab), pearson(&s, &sb))?; }
                }
            }
            // 2. enrichment over reproducible perturbations
            for (lib, _, sets) in &libs {
                if sets.is_empty() || rp.is_empty() { continue; }
                let null: Vec<Vec<usize>> = sets.iter().map(|s| s.iter().map(|&j| perm[j]).collect()).collect();
                let zb: Vec<Vec<f64>> = rp.par_iter().map(|&i| page(b.row(i), sets)).collect();
                let nb: Vec<Vec<f64>> = rp.par_iter().map(|&i| page(b.row(i), &null)).collect();
                let rate = |z: &Vec<Vec<f64>>| z.iter().flatten().filter(|x| x.abs() > 3.).count() as f64 / z.iter().map(|x| x.len()).sum::<usize>().max(1) as f64;
                for (k, p) in &preds {
                    let zp: Vec<Vec<f64>> = rp.par_iter().map(|&i| page(p.row(i), sets)).collect();
                    let np_: Vec<Vec<f64>> = rp.par_iter().map(|&i| page(p.row(i), &null)).collect();
                    let (mut sm, mut sp, mut hit, mut prec, mut both, mut opp) = (0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
                    let (mut fx, mut fy) = (vec![], vec![]);
                    for (a, c) in zp.iter().zip(&zb) { for (&x, &y) in a.iter().zip(c) { fx.push(x); fy.push(y);
                        let (sx, sy) = (x.abs() > 3., y.abs() > 3.); if sy { sm += 1; if sx && x * y > 0. { hit += 1; } } if sx { sp += 1; if sy && x * y > 0. { prec += 1; } }
                        if sx && sy { both += 1; if x * y < 0. { opp += 1; } } } }
                    // precision at matched calls: the sm (perturbation, set) pairs with the largest |z| of the prediction, against significance in replicate B
                    let mut ord: Vec<usize> = (0..fx.len()).collect(); let kk = sm.min(fx.len()); if kk > 0 { ord.select_nth_unstable_by(kk - 1, |&a, &c| fx[c].abs().total_cmp(&fx[a].abs())); }
                    let pm = ord[..kk].iter().filter(|&&i| fy[i].abs() > 3. && fx[i] * fy[i] > 0.).count() as f64 / kk.max(1) as f64;
                    writeln!(fe, "{sc}\t{rep}\t{k}\t{lib}\t{}\t{}\t{sm}\t{sp}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.5}\t{:.5}\t{pm:.4}", sets.len(), rp.len(), hit as f64 / sm.max(1) as f64,
                        prec as f64 / sp.max(1) as f64, opp as f64 / both.max(1) as f64, pearson(&fx, &fy), rate(&np_), rate(&nb))?; }
            }
            // 3a. regulators: response of each evaluation gene across all test perturbations
            if n >= 10 {
                let col = |p: &Prof, j: usize| -> Vec<f64> { (0..p.n).map(|i| p.at(i, j)).collect() };
                let mk: Vec<usize> = MARKERS.iter().filter_map(|m| gi.get(m).copied()).collect();
                for (k, p) in &preds {
                    let rho: Vec<f64> = (0..ng).into_par_iter().map(|j| spearman(&col(p, j), &col(&b, j))).collect();
                    let mut ok: Vec<f64> = rho.iter().copied().filter(|x| x.is_finite()).collect(); ok.sort_by(|a, b| a.total_cmp(b));
                    let med = if ok.is_empty() { f64::NAN } else { ok[ok.len() / 2] };
                    writeln!(fg, "{sc}\t{rep}\t{k}\tALL_MEDIAN\t{med:.4}\t")?;
                    // the 500 genes with the largest variance across test perturbations in replicate B
                    let var: Vec<f64> = (0..ng).map(|j| { let c = col(&b, j); let m = c.iter().sum::<f64>() / c.len() as f64; c.iter().map(|x| (x - m).powi(2)).sum::<f64>() }).collect();
                    let mut vo: Vec<usize> = (0..ng).collect(); vo.sort_by(|&a, &c| var[c].total_cmp(&var[a])); let mut tv: Vec<f64> = vo[..500.min(ng)].iter().map(|&j| rho[j]).filter(|x| x.is_finite()).collect(); tv.sort_by(|a, b| a.total_cmp(b));
                    writeln!(fg, "{sc}\t{rep}\t{k}\tTOP500_MEDIAN\t{:.4}\t", if tv.is_empty() { f64::NAN } else { tv[tv.len() / 2] })?;
                    for &j in &mk { let (x, y) = (col(p, j), col(&b, j)); let top = |v: &[f64]| -> HashSet<usize> { let mut o: Vec<usize> = (0..v.len()).collect(); o.sort_by(|&a, &c| v[c].abs().total_cmp(&v[a].abs())); o.into_iter().take(20).collect() };
                        let ov = top(&x).intersection(&top(&y)).count(); writeln!(fg, "{sc}\t{rep}\t{k}\t{}\t{:.4}\t{ov}", genes[j], rho[j])?; }
                }
            }
            // 3b. pre-specified pathways in the patient cohorts
            if sc == "luoma" || sc == "feline" {
                let ps: Vec<(String, Vec<usize>)> = hall.iter().filter(|(nm, _)| PATHWAYS.contains(&nm.as_str())).map(|(nm, g)| (nm.clone(), g.iter().filter_map(|y| gi.get(y.as_str()).copied()).collect::<Vec<_>>())).filter(|x| x.1.len() >= 10).collect();
                let sets: Vec<Vec<usize>> = ps.iter().map(|x| x.1.clone()).collect();
                let zb: Vec<Vec<f64>> = (0..n).map(|i| page(b.row(i), &sets)).collect();
                for (k, p) in &preds { let zp: Vec<Vec<f64>> = (0..n).map(|i| page(p.row(i), &sets)).collect();
                    for (s, (nm, _)) in ps.iter().enumerate() { let x: Vec<f64> = zp.iter().map(|v| v[s]).collect(); let y: Vec<f64> = zb.iter().map(|v| v[s]).collect();
                        let sel: Vec<usize> = (0..n).filter(|&i| y[i].abs() > 2.).collect(); let ag = sel.iter().filter(|&&i| x[i] * y[i] > 0.).count() as f64 / sel.len().max(1) as f64;
                        writeln!(fw, "{sc}\t{rep}\t{k}\t{nm}\t{n}\t{:.3}\t{:.3}\t{:.4}\t{ag:.4}", x.iter().sum::<f64>() / n as f64, y.iter().sum::<f64>() / n as f64, pearson(&x, &y))?; } }
            }
            eprintln!("{sc} rep {rep} done");
        }
    }
    Ok(())
}
