//! Published findings on predicted profiles. A finding is a set of perturbations, a gene set and the expected direction
//! of the mean response of the gene set (findings.tsv, fixed before the analysis). For every test perturbation of a
//! finding, the score is the mean z-score over the genes of the set that are outside the panel, without the targets of the
//! perturbation, in the prediction of each method, in replicate A and in the held-out replicate B. Scores are averaged
//! over the splits in which the perturbation is a test perturbation. Null: random gene sets of the same size drawn from
//! the evaluation genes, scored on the same perturbations.
//! Inputs: findings.tsv, the Hallmark library (for gene sets given as hallmark:NAME) and the DUMP directory of `improve`.
//! Outputs: OUT/perts.tsv (finding, dataset, perturbation, kind, score) and OUT/summary.tsv.
use anyhow::Result;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::Write;

const KINDS: [&str; 5] = ["method", "ref", "mc", "repA", "repB"];
const NNULL: usize = 2000;

struct Finding { id: String, datasets: Vec<String>, perts: Vec<String>, min_dose: f64, genes: Vec<String>, sign: f64 }

fn load(p: &str, n: usize, g: usize) -> Option<Vec<f32>> {
    let b = std::fs::read(p).ok()?;
    if b.len() != n * g * 4 { return None; }
    Some(b.chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect())
}

/// targets of a perturbation name: gene symbols joined by '_' (combinations), or a drug name before '|'
fn targets(p: &str) -> (Vec<String>, Option<f64>) {
    match p.split_once('|') {
        Some((d, dose)) => (vec![d.trim().to_string()], dose.trim().parse().ok()),
        None => (p.split('_').map(|x| x.to_string()).collect(), None),
    }
}

fn matches(pat: &[String], t: &str) -> bool {
    pat.iter().any(|q| match q.strip_suffix('*') { Some(pre) => t.starts_with(pre) && t[pre.len()..].chars().next().map_or(false, |c| c.is_ascii_alphanumeric()), None => q == t })
}

fn lcg(s: &mut u64) -> u64 { *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); *s >> 33 }

fn median(v: &mut Vec<f64>) -> f64 {
    if v.is_empty() { return f64::NAN; }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap()); let n = v.len();
    if n % 2 == 1 { v[n / 2] } else { 0.5 * (v[n / 2 - 1] + v[n / 2]) }
}

fn pearson(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64; if x.len() < 3 { return f64::NAN; }
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let (mut sxy, mut sxx, mut syy) = (0., 0., 0.);
    for (a, b) in x.iter().zip(y) { sxy += (a - mx) * (b - my); sxx += (a - mx).powi(2); syy += (b - my).powi(2); }
    sxy / (sxx * syy).sqrt()
}

pub fn run(spec: &str, gsdir: &str, dump: &str, out: &str) -> Result<()> {
    let hall: HashMap<String, Vec<String>> = std::fs::read_to_string(format!("{gsdir}/MSigDB_Hallmark_2020.gmt"))?.lines().filter_map(|l| {
        let mut it = l.split('\t'); let name = it.next()?.to_string();
        Some((name, it.filter(|x| !x.is_empty()).map(|x| x.split(',').next().unwrap().to_string()).collect())) }).collect();
    let list = |s: &str| -> Vec<String> { s.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect() };
    let fs: Vec<Finding> = std::fs::read_to_string(spec)?.lines().skip(1).filter(|l| !l.trim().is_empty()).map(|l| {
        let x: Vec<&str> = l.split('\t').collect();
        let genes = match x[4].strip_prefix("hallmark:") { Some(n) => hall.get(n).cloned().unwrap_or_else(|| panic!("no Hallmark set {n}")), None => list(x[4]) };
        // drug names contain commas inside parentheses: split on "," only outside parentheses
        let mut perts = vec![]; let mut cur = String::new(); let mut depth = 0i32;
        for ch in x[2].chars() { match ch { '(' => { depth += 1; cur.push(ch) } ')' => { depth -= 1; cur.push(ch) } ',' if depth == 0 => { perts.push(cur.trim().to_string()); cur.clear() } _ => cur.push(ch) } }
        if !cur.trim().is_empty() { perts.push(cur.trim().to_string()); }
        Finding { id: x[0].into(), datasets: list(x[1]), perts, min_dose: x[3].parse().unwrap_or(0.), genes, sign: x[5].parse().unwrap() }
    }).collect();
    std::fs::create_dir_all(out)?;
    let mut fp = std::fs::File::create(format!("{out}/perts.tsv"))?;
    writeln!(fp, "finding\tdataset\tperturbation\tn_splits\tn_genes\tkind\tscore")?;
    let mut fsum = std::fs::File::create(format!("{out}/summary.tsv"))?;
    writeln!(fsum, "finding\tdataset\tn_perts\tn_genes\tkind\tmedian_score\texpected_sign_frac\tcorr_repB\tnull_p")?;
    for f in &fs {
        for ds in &f.datasets {
            let Ok(gt) = std::fs::read_to_string(format!("{dump}/{ds}.genes.tsv")) else { eprintln!("{}: {ds} not dumped", f.id); continue };
            let genes: Vec<String> = gt.lines().map(String::from).collect(); let ng = genes.len();
            let gi: HashMap<&str, usize> = genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
            // per perturbation: sum of scores per kind, number of splits, set genes used; null sums per random set
            let mut acc: HashMap<String, (Vec<f64>, usize, usize, Vec<Vec<f64>>)> = HashMap::new();
            for rep in 0..64 {
                let Ok(pt) = std::fs::read_to_string(format!("{dump}/{ds}.r{rep}.perts.tsv")) else { continue };
                let rows: Vec<String> = pt.lines().skip(1).map(|l| l.split('\t').next().unwrap().to_string()).collect(); let n = rows.len();
                let hit: Vec<usize> = (0..n).filter(|&i| { let (t, dose) = targets(&rows[i]);
                    t.iter().all(|x| matches(&f.perts, x)) && dose.map_or(true, |d| d >= f.min_dose) }).collect();
                if hit.is_empty() { continue; }
                let mats: Vec<Option<Vec<f32>>> = KINDS.iter().map(|k| load(&format!("{dump}/{ds}.r{rep}.{k}.f32"), n, ng)).collect();
                if mats[4].is_none() { continue; }
                for &i in &hit {
                    let (t, _) = targets(&rows[i]); let tset: HashSet<&str> = t.iter().map(|x| x.as_str()).collect();
                    let cols: Vec<usize> = f.genes.iter().filter(|g| !tset.contains(g.as_str())).filter_map(|g| gi.get(g.as_str()).copied()).collect::<HashSet<_>>().into_iter().collect();
                    if cols.is_empty() { continue; }
                    let sc: Vec<f64> = mats.iter().map(|m| m.as_ref().map_or(f64::NAN, |m| cols.iter().map(|&j| m[i * ng + j] as f64).sum::<f64>() / cols.len() as f64)).collect();
                    // null: random gene sets of the same size from the evaluation genes, same seed for every split
                    let mut s = 11u64 + cols.len() as u64;
                    let nulls: Vec<Vec<usize>> = (0..NNULL).map(|_| (0..cols.len()).map(|_| (lcg(&mut s) as usize) % ng).collect()).collect();
                    let nv: Vec<Vec<f64>> = nulls.par_iter().map(|c| mats.iter().map(|m| m.as_ref().map_or(f64::NAN, |m| c.iter().map(|&j| m[i * ng + j] as f64).sum::<f64>() / c.len() as f64)).collect()).collect();
                    let e = acc.entry(rows[i].clone()).or_insert((vec![0.; KINDS.len()], 0, cols.len(), vec![vec![0.; KINDS.len()]; NNULL]));
                    for k in 0..KINDS.len() { e.0[k] += sc[k]; for r in 0..NNULL { e.3[r][k] += nv[r][k]; } }
                    e.1 += 1;
                }
            }
            if acc.is_empty() { eprintln!("{}: {ds} no test perturbation", f.id); continue; }
            let mut names: Vec<&String> = acc.keys().collect(); names.sort();
            let ngenes = acc.values().map(|v| v.2).max().unwrap();
            let score = |p: &String, k: usize| { let e = &acc[p]; e.0[k] / e.1 as f64 };
            for p in &names { for (k, kn) in KINDS.iter().enumerate() { writeln!(fp, "{}\t{ds}\t{p}\t{}\t{}\t{kn}\t{:.4}", f.id, acc[*p].1, acc[*p].2, score(p, k))?; } }
            let b: Vec<f64> = names.iter().map(|p| score(p, 4)).collect();
            for (k, kn) in KINDS.iter().enumerate() {
                let v: Vec<f64> = names.iter().map(|p| score(p, k)).collect();
                if v.iter().any(|x| x.is_nan()) { continue; }
                let med = median(&mut v.clone());
                let frac = v.iter().filter(|&&x| x * f.sign > 0.).count() as f64 / v.len() as f64;
                // null P: share of random sets whose median score over the same perturbations is at least as extreme in the expected direction
                let ge = (0..NNULL).filter(|&r| { let mut nv: Vec<f64> = names.iter().map(|p| { let e = &acc[*p]; e.3[r][k] / e.1 as f64 }).collect(); median(&mut nv) * f.sign >= med * f.sign }).count();
                let pn = (ge + 1) as f64 / (NNULL + 1) as f64;
                writeln!(fsum, "{}\t{ds}\t{}\t{ngenes}\t{kn}\t{med:.4}\t{frac:.3}\t{:.3}\t{pn:.4}", f.id, names.len(), if k == 4 { f64::NAN } else { pearson(&v, &b) })?;
            }
        }
    }
    Ok(())
}
