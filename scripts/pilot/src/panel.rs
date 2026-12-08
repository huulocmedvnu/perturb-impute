//! Panels chosen on several atlases and their transfer to cell types outside them.
//! Greedy MMSE never forms a residual covariance: each atlas keeps its second moment as the smaller of
//! the Gram matrix (g x g) and the profiles (n x g), and the residual is S - L L^T with L of k columns.
use crate::eval::*;
use anyhow::Result;
use faer::{linalg::matmul::matmul, Accum, Mat, MatMut, MatRef, Par};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::Write;

pub struct Op { pub name: String, g: usize, n: usize, gram: bool, m: Vec<f32>, has: Vec<f64>, pub tr: f64, pub s0: Vec<f64>, d2: Vec<f64>, v: Vec<f64>, lam: Vec<f64> }
const NPROG: usize = 10;
fn dot(a: &[f32], b: &[f64]) -> f64 { a.iter().zip(b).map(|(x, y)| *x as f64 * y).sum() }
fn dotf(a: &[f32], b: &[f32]) -> f64 { a.iter().zip(b).map(|(x, y)| *x as f64 * *y as f64).sum() }
fn dd(a: &[f64], b: &[f64]) -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() }

impl Op {
    /// rows: profiles (row-major, genes of the atlas); columns are mapped to the reference genes, absent genes are zero
    pub fn new(name: &str, z: &[f32], n: usize, genes: &[String], rg: &[String], par: Par) -> Op {
        let gi: HashMap<&str, usize> = genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect(); let (g, ga) = (rg.len(), genes.len());
        let map: Vec<Option<usize>> = rg.iter().map(|x| gi.get(x.as_str()).copied()).collect(); let has: Vec<f64> = map.iter().map(|x| if x.is_some() { 1. } else { 0. }).collect();
        let mut zc = vec![0f32; n * g]; zc.par_chunks_mut(n).enumerate().for_each(|(j, c)| if let Some(s) = map[j] { for i in 0..n { c[i] = z[i * ga + s]; } });
        let nf = n as f64; let zr = MatRef::from_column_major_slice(&zc, n, g);
        let cjj: Vec<f64> = (0..g).map(|j| zc[j * n..(j + 1) * n].iter().map(|x| (*x as f64).powi(2)).sum::<f64>() / nf).collect();
        let np = has.iter().sum::<f64>(); let tr = cjj.iter().sum::<f64>() / np; let s0: Vec<f64> = (0..g).map(|j| cjj[j] - has[j]).collect();
        if n > g {
            let mut m = vec![0f32; g * g]; matmul(MatMut::from_column_major_slice_mut(&mut m, g, g), Accum::Replace, zr.transpose(), zr, 1. / n as f32, par);
            let d2: Vec<f64> = (0..g).into_par_iter().map(|j| m[j * g..(j + 1) * g].iter().enumerate().map(|(i, x)| { let v = *x as f64 - if i == j { has[j] } else { 0. }; v * v }).sum()).collect();
            Op { name: name.into(), g, n, gram: true, m, has, tr, s0, d2, v: vec![], lam: vec![] }
        } else {
            // diag(C^2)_j = z_j . (G z_j) / n with G = Z Z^T / n, without the g x g matrix
            let mut gm = vec![0f32; n * n]; matmul(MatMut::from_column_major_slice_mut(&mut gm, n, n), Accum::Replace, zr, zr.transpose(), 1. / n as f32, par);
            let mut w = vec![0f32; n * g]; matmul(MatMut::from_column_major_slice_mut(&mut w, n, g), Accum::Replace, MatRef::from_column_major_slice(&gm, n, n), zr, 1f32, par);
            let d2: Vec<f64> = (0..g).map(|j| dotf(&zc[j * n..(j + 1) * n], &w[j * n..(j + 1) * n]) / nf - 2. * cjj[j] * has[j] + has[j]).collect();
            Op { name: name.into(), g, n, gram: false, m: zc, has, tr, s0, d2, v: vec![], lam: vec![] }
        }
    }
    /// column j of the signal second moment S = C - D
    fn scol(&self, j: usize) -> Vec<f64> {
        let (g, n) = (self.g, self.n);
        let mut c: Vec<f64> = if self.gram { self.m[j * g..(j + 1) * g].iter().map(|x| *x as f64).collect() } else { let zb = &self.m[j * n..(j + 1) * n]; (0..g).into_par_iter().map(|i| dotf(&self.m[i * n..(i + 1) * n], zb) / n as f64).collect() };
        c[j] -= self.has[j]; c
    }
    /// S x
    fn sapply(&self, x: &[f64]) -> Vec<f64> {
        let (g, n) = (self.g, self.n);
        let mut y: Vec<f64> = if self.gram { (0..g).into_par_iter().map(|i| dot(&self.m[i * g..(i + 1) * g], x)).collect() } else {
            let t = (0..g).into_par_iter().fold(|| vec![0f64; n], |mut acc, j| { let xj = x[j]; if xj != 0. { for (a, z) in acc.iter_mut().zip(&self.m[j * n..(j + 1) * n]) { *a += xj * *z as f64; } } acc }).reduce(|| vec![0f64; n], |mut a, b| { for (p, q) in a.iter_mut().zip(b) { *p += q; } a });
            (0..g).into_par_iter().map(|j| dot(&self.m[j * n..(j + 1) * n], &t) / n as f64).collect()
        };
        for j in 0..g { y[j] -= self.has[j] * x[j]; } y
    }
    /// leading eigenvectors of S (subspace iteration with 2x oversampling), stored gene-major g x NPROG
    pub fn programs(&mut self) {
        let (g, m) = (self.g, 2 * NPROG); let mut s = 3u64; let mut q: Vec<Vec<f64>> = (0..m).map(|_| (0..g).map(|_| sm(&mut s) as f64 / u64::MAX as f64 - 0.5).collect()).collect();
        let orth = |q: &mut Vec<Vec<f64>>| { for i in 0..q.len() { for k in 0..i { let c = dd(&q[i], &q[k]); let (a, b) = q.split_at_mut(i); for (x, y) in b[0].iter_mut().zip(&a[k]) { *x -= c * y; } } let n = dd(&q[i], &q[i]).sqrt().max(1e-300); for x in q[i].iter_mut() { *x /= n; } } };
        orth(&mut q); for _ in 0..30 { q = q.iter().map(|x| self.sapply(x)).collect(); orth(&mut q); }
        let sq: Vec<Vec<f64>> = q.iter().map(|x| self.sapply(x)).collect(); let bm = Mat::from_fn(m, m, |i, j| dd(&q[i], &sq[j]));
        let e = bm.self_adjoint_eigen(faer::Side::Lower).unwrap(); let mut w: Vec<(f64, usize)> = (0..m).map(|i| (e.S()[i], i)).collect(); w.sort_by(|a, b| b.0.total_cmp(&a.0));
        self.v = vec![0f64; g * NPROG]; self.lam = w[..NPROG].iter().map(|x| x.0).collect();
        for (k, &(_, c)) in w[..NPROG].iter().enumerate() { for j in 0..g { self.v[j * NPROG + k] = (0..m).map(|i| q[i][j] * e.U()[(i, c)]).sum(); } }
    }
    /// x - V V^T x
    fn proj(&self, x: &[f64]) -> Vec<f64> { let c: Vec<f64> = (0..NPROG).map(|k| (0..self.g).map(|j| self.v[j * NPROG + k] * x[j]).sum()).collect(); (0..self.g).map(|j| x[j] - dd(&self.v[j * NPROG..(j + 1) * NPROG], &c)).collect() }
    pub fn proj_pub(&self, x: &[f64]) -> Vec<f64> { self.proj(x) }
    pub fn sapply_pub(&self, x: &[f64]) -> Vec<f64> { self.sapply(x) }
    /// second moment block C[rows, cols] / mean diagonal
    pub fn block(&self, r: &[usize], c: &[usize], par: Par) -> Mat<f64> {
        let (g, n) = (self.g, self.n);
        if self.gram { return Mat::from_fn(r.len(), c.len(), |i, j| self.m[c[j] * g + r[i]] as f64 / self.tr); }
        let take = |ix: &[usize]| { let mut v = vec![0f32; n * ix.len()]; v.par_chunks_mut(n).zip(ix).for_each(|(d, &j)| d.copy_from_slice(&self.m[j * n..(j + 1) * n])); v };
        let (zr, zc) = (take(r), take(c)); let mut o = vec![0f32; r.len() * c.len()];
        matmul(MatMut::from_column_major_slice_mut(&mut o, r.len(), c.len()), Accum::Replace, MatRef::from_column_major_slice(&zr, n, r.len()).transpose(), MatRef::from_column_major_slice(&zc, n, c.len()), 1. / n as f32, par);
        Mat::from_fn(r.len(), c.len(), |i, j| o[j * r.len() + i] as f64 / self.tr)
    }
}

/// sum of a gene-major block product: out = sum_j w_j L[j, ..t] over chunks, one partial vector per chunk
fn lt_times(l: &[f64], k: usize, t: usize, w: &[f64]) -> Vec<f64> {
    let g = w.len(); const CH: usize = 128;
    (0..g.div_ceil(CH)).into_par_iter().map(|c| { let mut acc = vec![0f64; t]; for j in c * CH..((c + 1) * CH).min(g) { let wj = w[j]; if wj != 0. { for (p, x) in acc.iter_mut().zip(&l[j * k..j * k + t]) { *p += wj * x; } } } acc })
        .reduce(|| vec![0f64; t], |mut x, y| { for (p, v) in x.iter_mut().zip(y) { *p += v; } x })
}
struct St { rd: Vec<f64>, q: Vec<f64>, l: Vec<f64>, res: f64, tot: f64, spec: bool }
/// one greedy step for one atlas: observe gene b with unit noise
fn step(o: &Op, s: &mut St, b: usize, t: usize, k: usize) {
    let g = o.g; let den = s.rd[b] + 1.; if den <= 1e-6 { return; }
    let lb: Vec<f64> = s.l[b * k..b * k + t].to_vec(); let sc = 1. / den.sqrt();
    let mut l = o.scol(b); { let lm = &s.l; l.par_iter_mut().enumerate().for_each(|(j, x)| *x = (*x - dd(&lm[j * k..j * k + t], &lb)) * sc); }
    // specific objective: the residual is scored after projection off the programs, v = P l, R v = S v - L (L^T v)
    let v = if s.spec { o.proj(&l) } else { l.clone() };
    let (mut rl, c) = rayon::join(|| o.sapply(&v), || lt_times(&s.l, k, t, &v));
    let ll = dd(&v, &v); let lm = &mut s.l;
    rl.par_iter_mut().zip(s.q.par_iter_mut()).zip(s.rd.par_iter_mut()).zip(lm.par_chunks_mut(k)).enumerate().for_each(|(j, (((r, qj), dj), row))| {
        *r -= dd(&row[..t], &c); let lj = l[j]; *qj += -2. * lj * *r + lj * lj * ll; *dj -= lj * lj; row[t] = lj; });
    s.res -= ll;
}
/// greedy MMSE over several atlases with unit noise. Residual R_a = S_a - L_a L_a^T, L_a stored gene-major (g x k).
/// gain_j = sum_a w_a ||R_a e_j||^2 / (R_a,jj + 1); w_a = 1/trace(S_a) (mean) or 1/trace(R_a) (geo). Atlases are updated in parallel.
/// cost: optional read cost of every gene; the gain of a gene is then divided by its cost (gain per read)
pub fn greedy_multi(ops: &[&Op], k: usize, geo: bool, spec: bool, allowed: Option<&[bool]>, cost: Option<&[f64]>) -> Vec<usize> {
    let g = ops[0].g;
    let mut used: Vec<bool> = (0..g).map(|j| allowed.is_some_and(|a| !a[j])).collect(); let k = k.min(used.iter().filter(|x| !**x).count()); let mut out = Vec::with_capacity(k);
    let mut st: Vec<St> = ops.iter().map(|o| {
        // ||P S e_j||^2 = ||S e_j||^2 - sum_k lam_k^2 V_jk^2; trace(P S P) = trace(S) - sum_k lam_k
        let (q, tot) = if spec { ((0..g).map(|j| o.d2[j] - (0..NPROG).map(|k| (o.lam[k] * o.v[j * NPROG + k]).powi(2)).sum::<f64>()).collect(), o.s0.iter().sum::<f64>() - o.lam.iter().sum::<f64>()) } else { (o.d2.clone(), o.s0.iter().sum::<f64>()) };
        St { rd: o.s0.clone(), q, l: vec![0f64; g * k], res: tot, tot, spec } }).collect();
    for t in 0..k {
        let w: Vec<f64> = st.iter().map(|s| if geo { 1. / s.res.max(1e-12) } else { 1. / s.tot }).collect();
        let b = (0..g).into_par_iter().filter(|&j| !used[j]).map(|j| ((0..st.len()).map(|a| { let d = st[a].rd[j] + 1.; if d > 1e-6 { w[a] * st[a].q[j] / d } else { 0. } }).sum::<f64>() / cost.map_or(1., |c| c[j]), j))
            .reduce(|| (f64::MIN, usize::MAX), |x, y| if y.0 > x.0 || (y.0 == x.0 && y.1 < x.1) { y } else { x }).1;
        used[b] = true; out.push(b);
        st.par_iter_mut().zip(ops.par_iter()).for_each(|(s, o)| step(o, s, b, t, k));
    }
    out
}

#[allow(clippy::too_many_arguments)]
pub fn bench(name: &str, t: &Prof, rg: &[String], ops: &[Op], train: &[usize], kref: usize, panels: &[(String, Vec<usize>)], budgets: &[usize], alphas: &[f64], maxp: usize, par: Par, f: &mut std::fs::File, fp: &mut std::fs::File) -> Result<()> {
    let gi: HashMap<&str, usize> = t.genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
    let rc: Vec<usize> = (0..rg.len()).filter(|&j| gi.contains_key(rg[j].as_str())).collect(); let ng = rc.len();
    let tpos: HashMap<usize, usize> = rc.iter().enumerate().map(|(p, &j)| (j, p)).collect();
    let mut st = 11u64; let mut sel: Vec<usize> = (0..t.perts.len()).collect(); if sel.len() > maxp { shuffle(&mut sel, &mut st); sel.truncate(maxp); sel.sort(); }
    let lay = |k: usize| Mat::from_fn(sel.len(), ng, |i, j| t.layers[k][sel[i] * t.genes.len() + gi[rg[rc[j]].as_str()]] as f64); let (a, b) = (lay(0), lay(1));
    let vt = topk(&a, 10, par);
    // reference rows: every panel gene measured in the screen, at any budget
    let mut rows_r: Vec<usize> = panels.iter().flat_map(|(_, p)| p.iter().copied()).filter(|j| tpos.contains_key(j)).collect::<HashSet<_>>().into_iter().collect(); rows_r.sort();
    let rix: HashMap<usize, usize> = rows_r.iter().enumerate().map(|(i, &j)| (j, i)).collect();
    let refs: Vec<(&str, Mat<f64>)> = { let mut m = Mat::<f64>::zeros(rows_r.len(), ng); for &x in train { m += &ops[x].block(&rows_r, &rc, par); } let c = train.len() as f64; for v in m.col_iter_mut() { for z in v.iter_mut() { *z /= c; } } vec![("multi", m), ("k562", ops[kref].block(&rows_r, &rc, par))] };
    // FIXEDEVAL: every budget is scored on the genes outside the largest panel, so that panel sizes are compared on the same genes
    let kbig = budgets.iter().copied().max().unwrap_or(0); let fixed = std::env::var("FIXEDEVAL").is_ok();
    for &kb in budgets {
        let use_: Vec<(&str, Vec<usize>)> = panels.iter().filter(|(_, p)| p.len() >= kb).map(|(m, p)| (m.as_str(), p[..kb].iter().copied().filter(|j| tpos.contains_key(j)).collect())).collect();
        let kev = if fixed { kbig } else { kb };
        let uni: HashSet<usize> = panels.iter().filter(|(_, p)| p.len() >= kev).flat_map(|(_, p)| p[..kev].iter().copied().filter(|j| tpos.contains_key(j)).map(|j| tpos[&j]).collect::<Vec<_>>()).collect(); let u: Vec<usize> = (0..ng).filter(|j| !uni.contains(j)).collect();
        let qg = Mat::from_fn(u.len(), 10, |i, j| vt[(u[i], j)]).qr().compute_thin_Q();
        let (au, bu) = (cols(&a, &u), cols(&b, &u)); let (ra, rb) = (resid(&au, &qg), resid(&bu, &qg)); let half = corr_rows(&au, &bu); let second = corr_rows(&ra, &rb);
        let te: Vec<usize> = (0..sel.len()).filter(|&i| half[i] >= 0.2).collect(); let xr = rows(&rb, &te); let sec: Vec<f64> = te.iter().map(|&i| second[i]).collect();
        let nm = use_.len(); let jobs: Vec<(usize, usize, usize)> = (0..refs.len()).flat_map(|r| (0..alphas.len()).flat_map(move |al| (0..nm).map(move |m| (r, al, m)))).collect();
        let fits: Vec<(Vec<f64>, f64, f64)> = jobs.par_iter().map(|&(r, al, m)| { let (rm, p) = (&refs[r].1, &use_[m].1);
            let ri: Vec<usize> = p.iter().map(|j| rix[j]).collect(); let sk: Vec<usize> = p.iter().map(|j| tpos[j]).collect();
            let ss = Mat::from_fn(ri.len(), ri.len(), |i, j| rm[(ri[i], sk[j])]); let su = Mat::from_fn(ri.len(), u.len(), |i, j| rm[(ri[i], u[j])]);
            let y = apply(ss, &su, alphas[al], &cols(&a, &sk), Par::Seq); let sp = corr_rows(&resid(&rows(&y, &te), &qg), &xr);
            let (tot, hit, opp, calls) = de(&au, &bu, &y); (sp, hit as f64 / tot.max(1) as f64, opp as f64 / calls.max(1) as f64) }).collect();
        for (ji, &(r, al, m)) in jobs.iter().enumerate() {
            let (rn, mn, np) = (refs[r].0, use_[m].0, use_[m].1.len()); let (sp, rec, op) = &fits[ji];
            let kx = use_.iter().position(|x| x.0 == "k562"); let b0 = kx.filter(|_| mn != "k562").map(|x| &fits[(r * alphas.len() + al) * nm + x].0); let alv = alphas[al];
            let (w, pv) = b0.map_or((f64::NAN, f64::NAN), |b0| { let d: Vec<f64> = sp.iter().zip(b0).map(|(x, y)| x - y).collect(); (d.iter().filter(|x| **x > 0.).count() as f64 / d.len().max(1) as f64, wilcoxon(&d)) });
            let rat: Vec<f64> = sp.iter().zip(&sec).map(|(x, y)| x / y).collect();
            writeln!(f, "{name}\t{kb}\t{rn}\t{alv}\t{mn}\t{np}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{w:.3}\t{pv:.2e}", u.len(), te.len(), med(sp), med(&rat), rec, op)?;
            if kb == 500 { for (k, &i) in te.iter().enumerate() { writeln!(fp, "{name}\t{rn}\t{alv}\t{mn}\t{}\t{:.5}\t{:.5}", t.perts[sel[i]], sp[k], sec[k])?; } }
        }
        f.flush()?;
    }
    Ok(())
}
