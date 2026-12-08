//! Comparators for the model: low-rank matrix completion (soft-impute) and a kernel correction of the ridge residual
use crate::eval::*;
use faer::{Mat, Par, Side}; use faer::linalg::solvers::Solve;

/// soft-impute (Mazumder, Hastie and Tibshirani 2010) on rows [observed full rows; test rows with the panel only].
/// Columns: the p panel genes, then the q other genes. The penalty is chosen on a fifth of the full rows whose
/// other genes are hidden. Returns the completed other genes of the test rows.
pub fn softimpute(full: &Mat<f64>, test: &Mat<f64>, p: usize, par: Par) -> Mat<f64> {
    // the 100 x 100 Gram product, the small row products and the power iteration run sequentially (thread hand-offs dominate at that size)
    let sq = Par::Seq;
    let (nf, nt, m) = (full.nrows(), test.nrows(), full.ncols()); let q = m - p; let n = nf + nt; const K: usize = 100;
    let obs = Mat::from_fn(n, m, |i, j| if i < nf { full[(i, j)] } else if j < p { test[(i - nf, j)] } else { 0. });
    let hold: Vec<usize> = (0..nf).filter(|i| i % 5 == 0).collect();
    // rank-capped soft-impute along a decreasing penalty path; the top singular subspace is tracked by one warm-started
    // subspace iteration per sweep. miss: rows whose other genes are hidden. Returns the fitted other genes of the miss rows (in that order).
    let run = |miss: &[usize], lams: &[f64], keep: &mut dyn FnMut(usize, &Mat<f64>)| {
        let mut z = obs.clone(); let k = K.min(n).min(m); let mut st = 5u64; let mut v = Mat::from_fn(m, k, |_, _| (sm(&mut st) as f64 / u64::MAX as f64) - 0.5);
        for (li, &lam) in lams.iter().enumerate() {
            let mut fit = Mat::<f64>::zeros(miss.len(), q);
            for _ in 0..20 {
                let y = mul(z.as_ref(), v.as_ref(), par); let qy = y.qr().compute_thin_Q(); let bm = mul(qy.transpose(), z.as_ref(), par);
                let e = mul(bm.as_ref(), bm.transpose(), sq).self_adjoint_eigen(Side::Lower).unwrap(); let w = e.U(); let kk = qy.ncols();
                let sv: Vec<f64> = (0..kk).map(|c| e.S()[c].max(0.).sqrt()).collect(); let um = mul(rows(&qy, miss).as_ref(), w, sq); let wtb = mul(w.transpose(), bm.as_ref(), par);
                v = wtb.transpose().to_owned(); for c in 0..kk { let d = sv[c].max(1e-12); for j in 0..m { v[(j, c)] /= d; } }
                // completed values of the other genes: U diag(s - lam)_+ V^T
                let sh = Mat::from_fn(kk, q, |c, j| if sv[c] > lam { wtb[(c, p + j)] * (sv[c] - lam) / sv[c] } else { 0. });
                fit = mul(um.as_ref(), sh.as_ref(), par); for j in 0..q { for (a, &i) in miss.iter().enumerate() { z[(i, p + j)] = fit[(a, j)]; } }
            }
            keep(li, &fit);
        }
    };
    let s0 = { let mut x = Mat::from_fn(m, 1, |_, _| 1.); let mut l = 0.; for _ in 0..50 { let y = mul(obs.transpose(), mul(obs.as_ref(), x.as_ref(), sq).as_ref(), sq); l = (0..m).map(|i| y[(i, 0)].powi(2)).sum::<f64>().sqrt(); x = Mat::from_fn(m, 1, |i, _| y[(i, 0)] / l.max(1e-12)); } l.sqrt() };
    let lams: Vec<f64> = [0.2, 0.1, 0.05, 0.025, 0.0125].iter().map(|f| f * s0).collect();
    let mut sc = vec![0f64; lams.len()]; let mc: Vec<usize> = hold.iter().copied().chain(nf..n).collect();
    run(&mc, &lams, &mut |li, x| { let (mut e, mut t) = (0., 0.); for (a, &i) in hold.iter().enumerate() { for j in 0..q { e += (x[(a, j)] - full[(i, p + j)]).powi(2); t += full[(i, p + j)].powi(2); } } sc[li] = e / t.max(1e-12); });
    let best = (0..lams.len()).min_by(|&a, &b| sc[a].total_cmp(&sc[b])).unwrap();
    let mut out = Mat::zeros(nt, q); let mt: Vec<usize> = (nf..n).collect();
    run(&mt, &lams[..=best], &mut |li, x| { if li == best { out = Mat::from_fn(nt, q, |i, j| x[(i, j)]); } });
    out
}

fn rbf(a: &Mat<f64>, b: &Mat<f64>, h2: f64) -> Mat<f64> {
    let na: Vec<f64> = (0..a.nrows()).map(|i| (0..a.ncols()).map(|j| a[(i, j)].powi(2)).sum()).collect(); let nb: Vec<f64> = (0..b.nrows()).map(|i| (0..b.ncols()).map(|j| b[(i, j)].powi(2)).sum()).collect();
    let ab = mul(a.as_ref(), b.transpose(), Par::Seq); Mat::from_fn(a.nrows(), b.nrows(), |i, j| (-(na[i] + nb[j] - 2. * ab[(i, j)]).max(0.) / (2. * h2)).exp())
}

/// kernel ridge (Gaussian kernel, median bandwidth) of the out-of-fold ridge residual of the pilot on its panel profile.
/// The penalty, including no correction, is chosen by five-fold CV on the pilot. Returns the correction for the test rows.
pub fn kernel_resid(px: &Mat<f64>, r: &Mat<f64>, folds: &[usize], tx: &Mat<f64>) -> Mat<f64> {
    let n = px.nrows(); let mut d2 = vec![]; for i in 0..n { for j in i + 1..n { d2.push((0..px.ncols()).map(|k| (px[(i, k)] - px[(j, k)]).powi(2)).sum::<f64>()); } }
    d2.sort_by(|a, b| a.total_cmp(b)); let h2 = d2.get(d2.len() / 2).copied().unwrap_or(1.).max(1e-9);
    let gs = [f64::INFINITY, 10., 1., 0.1];
    let fit = |tr: &[usize], g: f64, xo: &Mat<f64>| -> Mat<f64> {
        if g.is_infinite() || tr.is_empty() { return Mat::zeros(xo.nrows(), r.ncols()); }
        let xt = Mat::from_fn(tr.len(), px.ncols(), |i, j| px[(tr[i], j)]); let mut k = rbf(&xt, &xt, h2); for i in 0..tr.len() { k[(i, i)] += g; }
        let rt = Mat::from_fn(tr.len(), r.ncols(), |i, j| r[(tr[i], j)]); let a = k.llt(Side::Lower).unwrap().solve(rt); mul(rbf(xo, &xt, h2).as_ref(), a.as_ref(), Par::Seq) };
    let sc: Vec<f64> = gs.iter().map(|&g| { let mut e = 0.; for d in 0..5 { let tr: Vec<usize> = (0..n).filter(|&i| folds[i] != d).collect(); let ho: Vec<usize> = (0..n).filter(|&i| folds[i] == d).collect(); if ho.is_empty() { continue; }
        let xo = Mat::from_fn(ho.len(), px.ncols(), |i, j| px[(ho[i], j)]); let c = fit(&tr, g, &xo); for (a, &i) in ho.iter().enumerate() { for j in 0..r.ncols() { e += (r[(i, j)] - c[(a, j)]).powi(2); } } } e }).collect();
    let b = (0..gs.len()).min_by(|&a, &c| sc[a].total_cmp(&sc[c])).unwrap(); let all: Vec<usize> = (0..n).collect(); fit(&all, gs[b], tx)
}
