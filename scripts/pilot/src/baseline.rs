//! Reference-matching baselines: nearest atlas responses and sparse recovery on a dictionary of atlas responses
use crate::improve::Raw;
use faer::Mat;
use rayon::prelude::*;
use std::collections::HashMap;

/// pooled atlas responses on the panel genes (rows centered and scaled to unit norm) and on the evaluation genes
pub struct Dict { pub x: Vec<f32>, pub y: Vec<f32>, pub sc: Vec<f64>, pub n: usize, pub p: usize, pub q: usize }

pub fn dict(raws: &[&Raw], panel: &[&str], eval: &[&str]) -> Dict {
    let (p, q) = (panel.len(), eval.len()); let (mut x, mut y, mut sc) = (vec![], vec![], vec![]); let mut n = 0;
    for r in raws {
        let gi: HashMap<&str, usize> = r.genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect(); let g = r.genes.len();
        let ps: Vec<Option<usize>> = panel.iter().map(|s| gi.get(s).copied()).collect(); let qs: Vec<Option<usize>> = eval.iter().map(|s| gi.get(s).copied()).collect();
        for i in 0..r.perts.len() {
            let row = &r.z[i * g..(i + 1) * g]; let v: Vec<f64> = ps.iter().map(|o| o.map_or(0., |j| row[j] as f64)).collect();
            let m = v.iter().sum::<f64>() / p as f64; let s = v.iter().map(|a| (a - m).powi(2)).sum::<f64>().sqrt(); if s < 1e-9 { continue; }
            x.extend(v.iter().map(|a| ((a - m) / s) as f32)); y.extend(qs.iter().map(|o| o.map_or(0f32, |j| row[j]))); sc.push(s); n += 1;
        }
    }
    Dict { x, y, sc, n, p, q }
}

fn center(v: &[f64]) -> Vec<f64> { let m = v.iter().sum::<f64>() / v.len() as f64; let s = v.iter().map(|a| (a - m).powi(2)).sum::<f64>().sqrt().max(1e-12); v.iter().map(|a| (a - m) / s).collect() }
fn dots(d: &Dict, v: &[f64]) -> Vec<f64> { (0..d.n).map(|i| d.x[i * d.p..(i + 1) * d.p].iter().zip(v).map(|(a, b)| *a as f64 * b).sum()).collect() }

/// k nearest atlas responses by correlation on the panel, weighted average of their responses on the evaluation genes
pub fn knn(d: &Dict, xs: &Mat<f64>, k: usize) -> Mat<f64> {
    let rows: Vec<Vec<f64>> = (0..xs.nrows()).into_par_iter().map(|i| {
        let v = center(&(0..d.p).map(|j| xs[(i, j)]).collect::<Vec<_>>()); let s = dots(d, &v);
        let mut ix: Vec<usize> = (0..d.n).collect(); let k = k.min(d.n); ix.select_nth_unstable_by(k - 1, |&a, &b| s[b].total_cmp(&s[a]));
        let mut out = vec![0f64; d.q]; let mut w = 0.;
        for &a in &ix[..k] { let c = s[a].max(0.); if c == 0. { continue; } w += c; for (o, y) in out.iter_mut().zip(&d.y[a * d.q..(a + 1) * d.q]) { *o += c * *y as f64; } }
        if w > 0. { for o in out.iter_mut() { *o /= w; } } out }).collect();
    Mat::from_fn(xs.nrows(), d.q, |i, j| rows[i][j])
}

/// solve (A + eps I) c = b for a small dense symmetric system
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len(); for i in 0..n { a[i][i] += 1e-6 * (1. + a[i][i]); }
    for c in 0..n { let piv = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs())).unwrap(); a.swap(c, piv); b.swap(c, piv);
        for r in c + 1..n { let f = a[r][c] / a[c][c]; for k in c..n { a[r][k] -= f * a[c][k]; } b[r] -= f * b[c]; } }
    let mut x = vec![0.; n]; for c in (0..n).rev() { x[c] = (b[c] - (c + 1..n).map(|k| a[c][k] * x[k]).sum::<f64>()) / a[c][c]; } x
}

/// orthogonal matching pursuit with s atoms of the dictionary on the panel, then the same combination of the atoms on the evaluation genes
pub fn omp(d: &Dict, xs: &Mat<f64>, s: usize) -> Mat<f64> {
    let rows: Vec<Vec<f64>> = (0..xs.nrows()).into_par_iter().map(|i| {
        let v0: Vec<f64> = (0..d.p).map(|j| xs[(i, j)]).collect(); let m = v0.iter().sum::<f64>() / d.p as f64; let v: Vec<f64> = v0.iter().map(|a| a - m).collect(); let mut r = v.clone(); let mut at: Vec<usize> = vec![]; let mut c = vec![];
        for _ in 0..s.min(d.n) {
            let sc = dots(d, &r); let b = (0..d.n).filter(|a| !at.contains(a)).max_by(|&a, &b| sc[a].abs().total_cmp(&sc[b].abs())).unwrap(); at.push(b);
            let atom = |a: usize, j: usize| d.x[a * d.p + j] as f64;
            let g: Vec<Vec<f64>> = at.iter().map(|&a| at.iter().map(|&b| (0..d.p).map(|j| atom(a, j) * atom(b, j)).sum()).collect()).collect();
            let rhs: Vec<f64> = at.iter().map(|&a| (0..d.p).map(|j| atom(a, j) * v[j]).sum()).collect(); c = solve(g, rhs);
            for j in 0..d.p { r[j] = v[j] - at.iter().zip(&c).map(|(&a, w)| w * atom(a, j)).sum::<f64>(); }
        }
        // panel atoms are centered and unit norm; the evaluation part keeps the atlas scale divided by the same norm
        let mut out = vec![0f64; d.q]; for (&a, w0) in at.iter().zip(&c) { let w = w0 / d.sc[a]; let row = &d.y[a * d.q..(a + 1) * d.q]; for (o, y) in out.iter_mut().zip(row) { *o += w * *y as f64; } } out }).collect();
    Mat::from_fn(xs.nrows(), d.q, |i, j| rows[i][j])
}

/// up to `per` responses of every atlas on the given genes (zero where an atlas lacks a gene), evenly spaced
pub fn sample_rows(raws: &[&Raw], genes: &[&str], per: usize) -> Vec<Mat<f64>> {
    raws.iter().map(|r| { let gi: HashMap<&str, usize> = r.genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect(); let g = r.genes.len(); let ix: Vec<Option<usize>> = genes.iter().map(|s| gi.get(s).copied()).collect();
        let n = r.perts.len(); let k = per.min(n); let pick: Vec<usize> = (0..k).map(|i| i * n / k).collect();
        Mat::from_fn(k, genes.len(), |i, j| ix[j].map_or(0., |c| r.z[pick[i] * g + c] as f64)) }).collect()
}
