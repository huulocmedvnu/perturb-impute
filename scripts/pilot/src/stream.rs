//! Streaming ingest for large h5ad files: the sparse matrix is read in blocks of about 100 million entries and added to
//! per-group sums at once, so memory is (groups x kept genes), not the matrix. CSR (cells in rows) and CSC are both read.
//! Output identical to ingest.rs (same cells, halves, z-scores).
use crate::ingest::strings; use anyhow::Result; use hdf5::File; use rayon::prelude::*; use std::collections::{HashMap, HashSet};
const BLOCK: usize = 100_000_000;
fn blocks(ptr: &[i64]) -> Vec<(usize, usize)> { let mut v = vec![]; let mut a = 0; let n = ptr.len() - 1; while a < n { let mut b = a + 1; while b < n && (ptr[b + 1] - ptr[a]) as usize <= BLOCK { b += 1; } v.push((a, b)); a = b; } v }
pub fn run(f: &str, split: &str, strat: &str, universe: &str, out: &str, minc: usize) -> Result<()> {
    let t = std::time::Instant::now(); let h = File::open(f)?; let o = h.group("obs")?; let xk = std::env::var("XKEY").unwrap_or("X".into()); let x = h.group(&xk)?;
    let pcol = std::env::var("PCOL").unwrap_or("perturbation".into()); let ctl = std::env::var("CTL").unwrap_or("control".into());
    let genes = crate::ingest::index(&h.group("var")?)?; let nv = genes.len();
    let pert: Vec<String> = strings(&o, &pcol)?.into_iter().map(|p| if p == ctl { "control".into() } else { p }).collect(); let n = pert.len();
    let uni: HashSet<String> = std::fs::read_to_string(universe)?.lines().skip(1).map(|l| l.split('\t').next().unwrap().to_string()).collect();
    let mut gmap = vec![u32::MAX; nv]; let mut gl: Vec<String> = vec![]; let mut seen = HashSet::new(); for (j, g) in genes.iter().enumerate() { if uni.contains(g) && seen.insert(g.clone()) { gmap[j] = gl.len() as u32; gl.push(g.clone()); } } let ng = gl.len();
    let ptr: Vec<i64> = x.dataset("indptr")?.read_1d::<i64>()?.to_vec(); let csr = ptr.len() == n + 1; let (dd, di) = (x.dataset("data")?, x.dataset("indices")?);
    eprintln!("{} cells, {} genes ({} kept), {} entries, {}", n, nv, ng, ptr[ptr.len() - 1], if csr { "CSR" } else { "CSC" });
    let read = |a: usize, b: usize| -> Result<(Vec<f32>, Vec<i64>)> { let (s, e) = (ptr[a] as usize, ptr[b] as usize); Ok((dd.read_slice_1d::<f32, _>(s..e)?.to_vec(), di.read_slice_1d::<i64, _>(s..e)?.to_vec())) };
    // pass 1: library size of every cell over all genes
    // THIN=p: binomial thinning of every count, as in ingest.rs; cells are filtered on the full library
    let thin: Option<f64> = std::env::var("THIN").ok().map(|x| x.parse().unwrap()); let th = |v: f32, i: usize, j: usize| thin.map_or(v, |p| crate::ingest::thin_count(v, p, i, j));
    let pset: HashSet<u32> = std::env::var("PANEL").ok().map(|f| { let gi: HashMap<&str, u32> = gl.iter().enumerate().map(|(i, g)| (g.as_str(), i as u32)).collect(); std::fs::read_to_string(f).unwrap().lines().skip(1).filter_map(|l| gi.get(l.split('\t').nth(1).unwrap()).copied()).collect() }).unwrap_or_default();
    let mut lib = vec![0f64; n]; let mut lib0 = vec![0f64; n]; let mut pan = vec![0f64; n]; for (a, b) in blocks(&ptr) { let (d, ix) = read(a, b)?; let s = ptr[a] as usize;
        if csr { let v: Vec<(f64, f64, f64)> = (a..b).into_par_iter().map(|i| { let (mut l0, mut l, mut pn) = (0., 0., 0.); for k in ptr[i] as usize - s..ptr[i + 1] as usize - s { l0 += d[k] as f64; l += th(d[k], i, ix[k] as usize) as f64; let g = gmap[ix[k] as usize]; if g != u32::MAX && pset.contains(&g) { pn += d[k] as f64; } } (l0, l, pn) }).collect(); for (q, x) in v.into_iter().enumerate() { lib0[a + q] = x.0; lib[a + q] = x.1; pan[a + q] = x.2; } }
        else { for j in a..b { let pj = gmap[j] != u32::MAX && pset.contains(&gmap[j]); for k in ptr[j] as usize - s..ptr[j + 1] as usize - s { let i = ix[k] as usize; lib0[i] += d[k] as f64; lib[i] += th(d[k], i, j) as f64; if pj { pan[i] += d[k] as f64; } } } }
        eprintln!("pass 1 {b}/{} {:.0}s", ptr.len() - 1, t.elapsed().as_secs_f64()); }
    let lev: Vec<String> = if split.is_empty() { vec!["".into(); n] } else { strings(&o, split)? }; let st: Vec<String> = if strat.is_empty() { vec!["".into(); n] } else { strings(&o, strat)? };
    let mut levels: Vec<String> = lev.iter().cloned().collect::<HashSet<_>>().into_iter().collect(); levels.sort();
    // groups: per level, control and the two halves of every perturbation (same ordering rule as ingest.rs)
    let mut grp = vec![u32::MAX; n]; let mut gdesc: Vec<(usize, String, usize)> = vec![]; let mut lvinfo = vec![];
    for (li, l) in levels.iter().enumerate() { if l == "nan" { continue; } let mut by: HashMap<&str, Vec<usize>> = HashMap::new(); for i in 0..n { if lev[i] == *l && lib0[i] > 500. { by.entry(&pert[i]).or_default().push(i); } }
        let Some(c) = by.get("control") else { continue }; if c.len() < 50 { continue; } let cg = gdesc.len() as u32; for &i in c { grp[i] = cg; } gdesc.push((li, "control".into(), 2));
        let mut ps: Vec<&str> = by.iter().filter(|(k, v)| **k != "control" && **k != "nan" && **k != "None" && v.len() >= minc).map(|(k, _)| *k).collect(); ps.sort(); if ps.len() < 5 { continue; }
        for p in &ps { let mut ix = by[*p].clone(); ix.sort_by(|a, b| st[*a].cmp(&st[*b]).then(a.cmp(b))); for (k, &i) in ix.iter().enumerate() { grp[i] = (gdesc.len() + k % 2) as u32; } gdesc.push((li, p.to_string(), 0)); gdesc.push((li, p.to_string(), 1)); }
        lvinfo.push((li, cg as usize, ps.len())); }
    let ngr = gdesc.len(); eprintln!("{ngr} groups, {:.1} GB of sums", ngr as f64 * ng as f64 * 16. / 1e9);
    let mut cnt = vec![0f64; ngr]; for i in 0..n { if grp[i] != u32::MAX { cnt[grp[i] as usize] += 1.; } }
    let (mut sm, mut sq) = (vec![0f64; ngr * ng], vec![0f64; ngr * ng]);
    // pass 2: normalized values added to group sums; CSR blocks are split by group so that every task owns its rows of the sums
    for (a, b) in blocks(&ptr) { let (d, ix) = read(a, b)?; let s = ptr[a] as usize;
        if csr { let mut by: HashMap<u32, Vec<usize>> = HashMap::new(); for i in a..b { if grp[i] != u32::MAX { by.entry(grp[i]).or_default().push(i); } }
            let upd: Vec<(u32, Vec<(u32, f64)>)> = by.into_par_iter().map(|(gr, v)| { let mut acc: Vec<(u32, f64)> = vec![]; for i in v { let c = 1e4 / lib[i].max(1.); for k in ptr[i] as usize - s..ptr[i + 1] as usize - s { let g = gmap[ix[k] as usize]; if g != u32::MAX { acc.push((g, th(d[k], i, ix[k] as usize) as f64 * c)); } } } (gr, acc) }).collect();
            for (gr, acc) in upd { let o = gr as usize * ng; for (g, y) in acc { sm[o + g as usize] += y; sq[o + g as usize] += y * y; } } }
        else { let cols: Vec<(usize, Vec<(u32, f64)>)> = (a..b).into_par_iter().filter(|&j| gmap[j] != u32::MAX).map(|j| { let mut acc: Vec<(u32, f64)> = vec![]; for k in ptr[j] as usize - s..ptr[j + 1] as usize - s { let i = ix[k] as usize; if grp[i] != u32::MAX { acc.push((grp[i], th(d[k], i, j) as f64 * 1e4 / lib[i].max(1.))); } } (gmap[j] as usize, acc) }).collect();
            for (g, acc) in cols { for (gr, y) in acc { let o = gr as usize * ng + g; sm[o] += y; sq[o] += y * y; } } }
        eprintln!("pass 2 {b}/{} {:.0}s", ptr.len() - 1, t.elapsed().as_secs_f64()); }
    for (li, cg, np) in lvinfo { let l = &levels[li]; let gi: Vec<usize> = (cg + 1..cg + 1 + 2 * np).collect(); let nc = cnt[cg];
        let mv = |gr: usize, g: usize| { let m = sm[gr * ng + g] / cnt[gr]; (m, sq[gr * ng + g] - cnt[gr] * m * m) };
        let mut ss = vec![0f64; ng]; let mut df = nc - 1.; for g in 0..ng { ss[g] = mv(cg, g).1; } for &gr in &gi { for g in 0..ng { ss[g] += mv(gr, g).1; } df += cnt[gr] - 1.; }
        let keep: Vec<usize> = (0..ng).filter(|&g| ss[g] > 0. && mv(cg, g).0 > 0.).collect();
        let mut z: Vec<f32> = Vec::with_capacity(2 * np * keep.len()); for k in 0..2 { for p in 0..np { let gr = cg + 1 + 2 * p + k; for &g in &keep { z.push(((mv(gr, g).0 - mv(cg, g).0) / (ss[g] / df * (1. / cnt[gr] + 1. / nc)).sqrt()) as f32); } } }
        let l2: String = l.chars().filter(|c| c.is_ascii_alphanumeric()).collect(); let nm = if l2.is_empty() { out.to_string() } else { format!("{out}_{l2}") };
        std::fs::write(format!("{nm}.z.f32"), bytemuck::cast_slice(&z))?; std::fs::write(format!("{nm}.genes.tsv"), format!("gene\n{}\n", keep.iter().map(|&g| gl[g].as_str()).collect::<Vec<_>>().join("\n")))?;
        std::fs::write(format!("{nm}.meta.tsv"), format!("pert\tn\n{}\n", (0..np).map(|p| format!("{}\t{}", gdesc[cg + 1 + 2 * p].1, cnt[cg + 1 + 2 * p] + cnt[cg + 2 + 2 * p])).collect::<Vec<_>>().join("\n")))?;
        std::fs::write(format!("{nm}.ctrl.tsv"), format!("gene\tshare\n{}\n", (0..ng).filter(|&g| mv(cg, g).0 > 0.).map(|g| format!("{}\t{:.4e}", gl[g], mv(cg, g).0 / 1e4)).collect::<Vec<_>>().join("\n")))?;
        if !pset.is_empty() { let (mut pn, mut tot) = (0f64, 0f64); for i in 0..n { if grp[i] != u32::MAX && lev[i] == *l { pn += pan[i]; tot += lib0[i]; } } std::fs::write(format!("{nm}.share.txt"), format!("{:.6}\n", pn / tot))?; }
        eprintln!("{nm}: {np} perturbations x {} genes, control {nc} ({:.0}s)", keep.len(), t.elapsed().as_secs_f64()); }
    Ok(())
}
