//! h5ad (cells) -> PREFIX.z.f32 (half 0, half 1), PREFIX.genes.txt, PREFIX.meta.tsv
use anyhow::{anyhow, Result};
use hdf5::{types::{VarLenUnicode, VarLenAscii}, File, Group};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};

pub fn strings(g: &Group, k: &str) -> Result<Vec<String>> {
    if let Ok(sub) = g.group(k) {
        let cats = strings(&sub, "categories").or_else(|_| -> Result<Vec<String>> { Ok(sub.dataset("categories")?.read_1d::<f64>()?.iter().map(|x| x.to_string()).collect()) })?;
        let codes = sub.dataset("codes")?.read_1d::<i32>()?;
        return Ok(codes.iter().map(|&c| if c < 0 { "nan".into() } else { cats[c as usize].clone() }).collect());
    }
    let d = g.dataset(k)?;
    if let Ok(v) = d.read_1d::<VarLenUnicode>() { return Ok(v.iter().map(|s| s.to_string()).collect()); }
    if let Ok(v) = d.read_1d::<VarLenAscii>() { return Ok(v.iter().map(|s| s.to_string()).collect()); }
    if let Ok(v) = d.read_1d::<f64>() { return Ok(v.iter().map(|x| x.to_string()).collect()); }
    Err(anyhow!("cannot read {k}"))
}
pub fn index(g: &Group) -> Result<Vec<String>> {
    let nm: String = g.attr("_index")?.read_scalar::<VarLenUnicode>().map(|s| s.to_string()).or_else(|_| g.attr("_index").unwrap().read_scalar::<VarLenAscii>().map(|s| s.to_string()))?;
    strings(g, &nm)
}
fn strip_digits(p: &str, sep: char) -> String {
    match p.rfind(sep) { Some(i) if i + 1 < p.len() && p[i + 1..].bytes().all(|b| b.is_ascii_digit()) => p[..i].to_string(), _ => p.to_string() }
}
/// mode: plain | gseg (THP1 guides) | melanoma | drug ; split column makes one screen per level
pub fn run(f: &str, mode: &str, split: &str, strat: &str, single: bool, universe: &str, out: &str, minc: usize) -> Result<()> {
    let t = std::time::Instant::now();
    let h = File::open(f)?; let o = h.group("obs")?; let x = h.group("X")?;
    let genes = index(&h.group("var")?)?; let pcol = std::env::var("PCOL").unwrap_or("perturbation".into()); let ctl = std::env::var("CTL").unwrap_or("control".into()); let nobs = strings(&o, &pcol)?.len(); let nv = genes.len();
    let uni: HashSet<String> = std::fs::read_to_string(universe)?.lines().skip(1).map(|l| l.split('\t').next().unwrap().to_string()).collect();
    let mut gmap = vec![usize::MAX; nv]; let mut gl: Vec<String> = vec![]; let mut seen = HashSet::new();
    for (j, g) in genes.iter().enumerate() { if uni.contains(g) && seen.insert(g.clone()) { gmap[j] = gl.len(); gl.push(g.clone()); } }
    let ng = gl.len();
    let ptr: Vec<i64> = x.dataset("indptr")?.read_1d::<i64>()?.to_vec(); let idx: Vec<i32> = x.dataset("indices")?.read_1d::<i32>()?.to_vec(); let dat: Vec<f32> = x.dataset("data")?.read_1d::<f32>()?.to_vec();
    let csr = ptr.len() == nobs + 1;
    // library size over all genes, rows of kept genes
    let mut lib = vec![0f64; nobs]; let mut rows: Vec<Vec<(u32, f32)>> = vec![vec![]; nobs];
    // THIN=p: every count is kept read by read with probability p (shallower sequencing of the same cells); cells are filtered on the full library
    let thin: Option<f64> = std::env::var("THIN").ok().map(|x| x.parse().unwrap()); let th = |v: f32, i: usize, j: usize| thin.map_or(v, |p| thin_count(v, p, i, j));
    let pset: HashSet<usize> = std::env::var("PANEL").ok().map(|f| { let gi: HashMap<&str, usize> = gl.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect(); std::fs::read_to_string(f).unwrap().lines().skip(1).filter_map(|l| gi.get(l.split('\t').nth(1).unwrap()).copied()).collect() }).unwrap_or_default();
    let mut lib0 = vec![0f64; nobs];
    if csr { let r: Vec<(f64, f64, Vec<(u32, f32)>)> = (0..nobs).into_par_iter().map(|i| { let (mut l0, mut l) = (0.0, 0.0); let mut v = vec![]; for k in ptr[i] as usize..ptr[i + 1] as usize { let x = th(dat[k], i, idx[k] as usize); l0 += dat[k] as f64; l += x as f64; let g = gmap[idx[k] as usize]; if g != usize::MAX && x > 0. { v.push((g as u32, x)); } } (l0, l, v) }).collect();
        for (i, (l0, l, v)) in r.into_iter().enumerate() { lib0[i] = l0; lib[i] = l; rows[i] = v; } }
    else { for j in 0..nv { for k in ptr[j] as usize..ptr[j + 1] as usize { let i = idx[k] as usize; let x = th(dat[k], i, j); lib0[i] += dat[k] as f64; lib[i] += x as f64; if gmap[j] != usize::MAX && x > 0. { rows[i].push((gmap[j] as u32, x)); } } } }
    // mode "adamson": guide labels GENE_pDSnnn, non-targeting guides marked "(mod)", "*" for cells without a single guide
    let pert: Vec<String> = strings(&o, &pcol)?.into_iter().map(|p| if p == ctl || (mode == "adamson" && p.contains("(mod)")) { "control".into() } else if mode == "adamson" && p == "*" { "nan".into() } else { p }).collect();
    let nperts: Option<Vec<f64>> = if single { o.dataset("nperts").ok().and_then(|d| d.read_1d::<f64>().ok()).map(|v| v.to_vec()) } else { None };
    let lev: Vec<String> = if split.is_empty() { vec!["".into(); nobs] } else { strings(&o, split)? };
    let st: Vec<String> = if strat.is_empty() { vec!["".into(); nobs] } else { strings(&o, strat)? };
    let dose: Vec<String> = if mode == "drug" { strings(&o, "dose_value")? } else { vec![] };
    let label: Vec<String> = (0..nobs).map(|i| { let p = &pert[i]; if p == "control" { return p.clone(); } match mode { "gseg" => strip_digits(p, 'g'), "melanoma" => strip_digits(p, '_'), "drug" => format!("{p}|{}", dose[i]), "adamson" => p.split("_p").next().unwrap().to_string(), _ => p.clone() } }).collect();
    let mut levels: Vec<String> = lev.iter().cloned().collect::<HashSet<_>>().into_iter().collect(); levels.sort();
    for l in levels { if l == "nan" { continue; }
        let mut by: HashMap<&str, Vec<usize>> = HashMap::new();
        for i in 0..nobs { if lev[i] == l && lib0[i] > 500.0 && nperts.as_ref().map_or(true, |v| v[i] <= 1.0) { by.entry(&label[i]).or_default().push(i); } }
        let Some(ctrl) = by.get("control").cloned() else { continue };
        let mut ps: Vec<&str> = by.iter().filter(|(k, v)| **k != "control" && **k != "nan" && **k != "None" && v.len() >= minc).map(|(k, _)| *k).collect(); ps.sort();
        if ps.len() < 5 || ctrl.len() < 50 { eprintln!("{out} {l}: skipped ({} perturbations, {} control cells)", ps.len(), ctrl.len()); continue; }
        let ms = |ix: &[usize]| { let mut m = vec![0f64; ng]; let mut s = vec![0f64; ng]; for &i in ix { let c = 1e4 / lib[i].max(1.0); for &(g, v) in &rows[i] { let y = v as f64 * c; m[g as usize] += y; s[g as usize] += y * y; } } let n = ix.len() as f64; for g in 0..ng { m[g] /= n; s[g] -= n * m[g] * m[g]; } (m, s) };
        let (mc, sc) = ms(&ctrl); let nc = ctrl.len() as f64;
        let halves: Vec<[(Vec<f64>, Vec<f64>, f64); 2]> = ps.par_iter().map(|p| { let mut ix = by[*p].clone(); ix.sort_by(|a, b| st[*a].cmp(&st[*b]).then(a.cmp(b))); let a: Vec<usize> = ix.iter().step_by(2).copied().collect(); let b: Vec<usize> = ix.iter().skip(1).step_by(2).copied().collect(); let (m, s) = ms(&a); let (m2, s2) = ms(&b); [(m, s, a.len() as f64), (m2, s2, b.len() as f64)] }).collect();
        let mut ss = sc.clone(); let mut df = nc - 1.0; for h in &halves { for q in h { for g in 0..ng { ss[g] += q.1[g]; } df += q.2 - 1.0; } }
        let keep: Vec<usize> = (0..ng).filter(|&g| ss[g] > 0.0 && mc[g] > 0.0).collect();
        let mut z: Vec<f32> = vec![]; for k in 0..2 { for h in &halves { let q = &h[k]; for &g in &keep { z.push(((q.0[g] - mc[g]) / (ss[g] / df * (1.0 / q.2 + 1.0 / nc)).sqrt()) as f32); } } }
        let l2: String = l.chars().filter(|c| c.is_ascii_alphanumeric()).collect(); let nm = if l2.is_empty() { out.to_string() } else { format!("{out}_{l2}") };
        std::fs::write(format!("{nm}.z.f32"), bytemuck::cast_slice(&z))?; std::fs::write(format!("{nm}.genes.tsv"), format!("gene\n{}\n", keep.iter().map(|&g| gl[g].as_str()).collect::<Vec<_>>().join("\n")))?;
        std::fs::write(format!("{nm}.meta.tsv"), format!("pert\tn\n{}\n", ps.iter().map(|p| format!("{p}\t{}", by[*p].len())).collect::<Vec<_>>().join("\n")))?;
        std::fs::write(format!("{nm}.ctrl.tsv"), format!("gene\tshare\n{}\n", (0..ng).filter(|&g| mc[g] > 0.).map(|g| format!("{}\t{:.4e}", gl[g], mc[g] / 1e4)).collect::<Vec<_>>().join("\n")))?;
        if !pset.is_empty() { let cells: Vec<usize> = by.values().flatten().copied().collect(); let (mut pn, mut tot) = (0f64, 0f64); for &i in &cells { tot += lib0[i]; for &(g, v) in &rows[i] { if pset.contains(&(g as usize)) { pn += v as f64; } } } std::fs::write(format!("{nm}.share.txt"), format!("{:.6}\n", pn / tot))?; }
        eprintln!("{nm}: {} perturbations x {} genes, control {} ({:.1}s)", ps.len(), keep.len(), ctrl.len(), t.elapsed().as_secs_f64());
    }
    Ok(())
}
/// binomial thinning of one count, the same draw for the same cell and gene on every pass
pub fn thin_count(v: f32, p: f64, i: usize, j: usize) -> f32 { let n = v.round() as u64; let mut s = (i as u64).wrapping_mul(0x9E3779B97F4A7C15) ^ (j as u64).wrapping_mul(0xC2B2AE3D27D4EB4F); let mut k = 0u32; for _ in 0..n { if (crate::eval::sm(&mut s) >> 11) as f64 / (1u64 << 53) as f64 <= p { k += 1; } } k as f32 }
