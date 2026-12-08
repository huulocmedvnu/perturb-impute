//! Pseudobulk (guide x donor x condition) of the CD4 T cell screen -> z-scores, halves = donors 1+2 and 3+4, control subtracted within donor.
use crate::ingest::strings; use anyhow::Result; use hdf5::File; use rayon::prelude::*; use std::collections::HashMap;
pub fn run(f: &str, universe: &str, out: &str) -> Result<()> {
    let t = std::time::Instant::now(); let h = File::open(f)?; let o = h.group("obs")?; let x = h.group("X")?;
    let uni: HashMap<String, usize> = crate::eval::col0(universe)?.into_iter().enumerate().map(|(i, g)| (g, i)).collect(); let gn = strings(&h.group("var")?, "gene_name")?;
    let mut gmap = vec![u32::MAX; gn.len()]; let mut gl: Vec<String> = vec![]; let mut seen = std::collections::HashSet::new(); for (j, g) in gn.iter().enumerate() { if uni.contains_key(g) && seen.insert(g.clone()) { gmap[j] = gl.len() as u32; gl.push(g.clone()); } } let ng = gl.len();
    let (don, con, ty, pg) = (strings(&o, "donor_id")?, strings(&o, "culture_condition")?, strings(&o, "guide_type")?, strings(&o, "perturbed_gene_name")?); let nc: Vec<f64> = o.dataset("n_cells")?.read_1d::<f64>()?.to_vec(); let tc: Vec<f64> = o.dataset("total_counts")?.read_1d::<f64>()?.to_vec(); let n = don.len();
    let mut ds: Vec<String> = don.iter().cloned().collect::<std::collections::HashSet<_>>().into_iter().collect(); ds.sort(); let mut cs: Vec<String> = con.iter().cloned().collect::<std::collections::HashSet<_>>().into_iter().collect(); cs.sort();
    let mut tys: HashMap<&str, usize> = HashMap::new(); for q in &ty { *tys.entry(q).or_default() += 1; } eprintln!("{tys:?} donors {ds:?} cond {cs:?} genes {ng}");
    let lab: Vec<String> = (0..n).map(|i| if ty[i] == "non-targeting" { "control".into() } else { pg[i].clone() }).collect();
    let mut ps: Vec<String> = lab.iter().cloned().collect::<std::collections::HashSet<_>>().into_iter().collect(); ps.sort(); let pi: HashMap<&str, usize> = ps.iter().enumerate().map(|(i, p)| (p.as_str(), i)).collect();
    let slot: Vec<usize> = (0..n).map(|i| (pi[lab[i].as_str()] * 4 + ds.iter().position(|d| *d == don[i]).unwrap()) * cs.len() + cs.iter().position(|c| *c == con[i]).unwrap()).collect(); let ns = ps.len() * 4 * cs.len();
    // a guide-donor sample whose cell number is more than four times the median of the same guide and condition in the other donors (and above 200) is an expanded clone and is removed.
    // the remaining samples weigh at most 150 cells
    let gid = strings(&o, "guide_id")?; let kd: Vec<f64> = o.dataset("keep_for_DE")?.read_1d::<f64>().map(|v| v.to_vec()).unwrap_or(vec![1.; n]);
    let mut bg: HashMap<(&str, &str), Vec<usize>> = HashMap::new(); for i in 0..n { bg.entry((gid[i].as_str(), con[i].as_str())).or_default().push(i); }
    let mut wt: Vec<f64> = (0..n).map(|i| (nc[i].min(150.)) / nc[i].max(1.)).collect(); let (mut rmc, mut rmk) = (0, 0);
    for v in bg.values() { for &i in v { let ot: Vec<f64> = v.iter().filter(|&&j| don[j] != don[i]).map(|&j| nc[j]).collect(); let md = if ot.is_empty() { f64::NAN } else { crate::eval::med(&ot) }; if ty[i] != "non-targeting" && nc[i] > 200. && !(nc[i] <= 4. * md) { wt[i] = 0.; rmc += 1; } } }
    for i in 0..n { if kd[i] == 0. && ty[i] != "non-targeting" && wt[i] > 0. { wt[i] = 0.; rmk += 1; } }
    eprintln!("removed clones {rmc}, not kept for DE {rmk}");
    let (mut cells, mut tot) = (vec![0f64; ns], vec![0f64; ns]); for i in 0..n { cells[slot[i]] += nc[i] * wt[i]; tot[slot[i]] += tc[i] * wt[i]; }
    let ptr: Vec<i64> = x.dataset("indptr")?.read_1d::<i64>()?.to_vec(); let (dd, di) = (x.dataset("data")?, x.dataset("indices")?); let mut sum = vec![0f32; ns * ng];
    let mut a = 0; let mut shown = 0f64; while a < n { let mut b = a; while b < n && ptr[b + 1] - ptr[a] < 120_000_000 { b += 1; } if b == a { b = a + 1; } let (s, e) = (ptr[a] as usize, ptr[b] as usize);
        let d = dd.read_slice_1d::<f32, _>(s..e)?.to_vec(); let ix = di.read_slice_1d::<i32, _>(s..e)?.to_vec(); if a == 0 { for k in 0..(ptr[1] as usize) { shown += d[k] as f64; } eprintln!("first row sum {shown} total_counts {}", tc[0]); }
        // rows of one slot are summed by one task
        let mut by: HashMap<usize, Vec<usize>> = HashMap::new(); for i in a..b { by.entry(slot[i]).or_default().push(i); }
        struct P(*mut f32); unsafe impl Sync for P {} impl P { fn at(&self, o: usize) -> *mut f32 { unsafe { self.0.add(o) } } } let p = P(sum.as_mut_ptr());
        by.into_par_iter().for_each(|(sl, v)| { let row = unsafe { std::slice::from_raw_parts_mut(p.at(sl * ng), ng) }; for i in v { if wt[i] == 0. { continue; } let w = wt[i] as f32; for k in ptr[i] as usize - s..ptr[i + 1] as usize - s { let g = gmap[ix[k] as usize]; if g != u32::MAX { row[g as usize] += d[k] * w; } } } });
        eprintln!("{b}/{n} {:.0}s", t.elapsed().as_secs_f64()); a = b; }
    let cp = pi["control"];
    for (ci, c) in cs.iter().enumerate() {
        let sl = |p: usize, d: usize| (p * 4 + d) * cs.len() + ci; let ok = |p: usize| (0..2).all(|k| (0..2).all(|q| cells[sl(p, 2 * k + q)] >= 10.) && cells[sl(p, 2 * k)] + cells[sl(p, 2 * k + 1)] >= 25.);
        let keepp: Vec<usize> = (0..ps.len()).filter(|&p| p != cp && ok(p) && ps[p] != "nan").collect();
        let mean = |p: usize, d: usize, g: usize| sum[sl(p, d) * ng + g] as f64 * 1e4 / tot[sl(p, d)].max(1.);
        let hn = |p: usize, k: usize| cells[sl(p, 2 * k)] + cells[sl(p, 2 * k + 1)];
        let diff = |p: usize, k: usize, g: usize| { let (w1, w2) = (cells[sl(p, 2 * k)], cells[sl(p, 2 * k + 1)]); (w1 * (mean(p, 2 * k, g) - mean(cp, 2 * k, g)) + w2 * (mean(p, 2 * k + 1, g) - mean(cp, 2 * k + 1, g))) / (w1 + w2) };
        let col: Vec<Option<Vec<f32>>> = (0..ng).into_par_iter().map(|g| { let dv: Vec<(f64, f64)> = keepp.iter().map(|&p| (diff(p, 0, g), diff(p, 1, g))).collect(); let q: Vec<f64> = keepp.iter().zip(&dv).map(|(&p, (a, b))| (a - b).powi(2) / (1. / hn(p, 0) + 1. / hn(p, 1))).collect(); // expressed genes only: pooled control mean of at least 0.05 counts per 10,000. The variance is the larger of the median and the 1% trimmed mean estimates, because the median collapses to zero in sparse genes.
            if (0..4).map(|d| mean(cp, d, g)).sum::<f64>() / 4. < 0.05 { return None; }
            let mut qs = q.clone(); qs.sort_by(|a, b| a.total_cmp(b)); let m99 = (qs.len() as f64 * 0.99) as usize; let tm = qs[..m99].iter().sum::<f64>() / m99 as f64; let s2 = (crate::eval::med(&q) / 0.454936423119572).max(tm); if !(s2 > 0.) { return None; }
            let mut v = vec![0f32; 2 * keepp.len()]; for (i, &p) in keepp.iter().enumerate() { for k in 0..2 { let x = if k == 0 { dv[i].0 } else { dv[i].1 }; v[k * keepp.len() + i] = (x / (s2 * (1. / hn(p, k) + 1. / hn(cp, k))).sqrt()) as f32; } } Some(v) }).collect();
        let kg: Vec<usize> = (0..ng).filter(|&g| col[g].is_some()).collect(); let m = keepp.len(); let mut z = vec![0f32; 2 * m * kg.len()]; for (j, &g) in kg.iter().enumerate() { let v = col[g].as_ref().unwrap(); for r in 0..2 * m { z[r * kg.len() + j] = v[r]; } }
        let vv: Vec<f32> = (0..kg.len()).map(|j| ((0..2 * m).map(|r| (z[r * kg.len() + j] as f64).powi(2)).sum::<f64>() / (2 * m) as f64).sqrt() as f32).collect(); let mut w = vv.clone(); w.sort_by(|a, b| a.total_cmp(b)); eprintln!("z sd median {} 99% {} max {}", w[w.len() / 2], w[w.len() * 99 / 100], w[w.len() - 1]);
        let nm = format!("{out}_{c}"); std::fs::write(format!("{nm}.z.f32"), bytemuck::cast_slice(&z))?; std::fs::write(format!("{nm}.genes.tsv"), format!("gene\n{}\n", kg.iter().map(|&g| gl[g].as_str()).collect::<Vec<_>>().join("\n")))?; std::fs::write(format!("{nm}.meta.tsv"), format!("pert\tn\n{}\n", keepp.iter().map(|&p| format!("{}\t{}", ps[p], hn(p, 0) + hn(p, 1))).collect::<Vec<_>>().join("\n")))?;
        eprintln!("{nm}: {m} perturbations x {} genes, control cells {} {} ({:.0}s)", kg.len(), hn(cp, 0), hn(cp, 1), t.elapsed().as_secs_f64());
    } Ok(())
}
