//! Transfer, pilot learning curves and adaptive references.
use anyhow::Result;
use faer::{linalg::matmul::matmul, Accum, Mat, MatRef, Par, Side, prelude::Solve};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::Write;

pub struct Prof { pub perts: Vec<String>, pub genes: Vec<String>, pub layers: Vec<Vec<f32>> }
pub fn col0(f: &str) -> Result<Vec<String>> { Ok(std::fs::read_to_string(f)?.lines().skip(1).map(|l| l.split('\t').next().unwrap().to_string()).collect()) }
pub fn load(pre: &str, zf: &str) -> Result<Prof> {
    let perts = col0(&format!("{pre}.meta.tsv"))?; let genes = col0(&format!("{pre}.genes.tsv"))?; let n = perts.len() * genes.len();
    // each layer is read straight into its own buffer (little-endian f32), without a byte copy of the whole file
    anyhow::ensure!(n > 0, "{pre}: no perturbations or genes");
    use std::io::Read; let mut fh = std::fs::File::open(zf)?; let mut left = fh.metadata()?.len() as usize / 4; let mut layers: Vec<Vec<f32>> = vec![];
    while left > 0 { let m = n.min(left); let mut v = vec![0f32; m]; fh.read_exact(bytemuck::cast_slice_mut(&mut v))?; if cfg!(target_endian = "big") { for x in v.iter_mut() { *x = f32::from_bits(x.to_bits().swap_bytes()); } } layers.push(v); left -= m; }
    if layers.len() == 3 { layers.remove(0); }
    Ok(Prof { perts, genes, layers })
}
pub fn mul(a: MatRef<f64>, b: MatRef<f64>, par: Par) -> Mat<f64> { let mut c = Mat::zeros(a.nrows(), b.ncols()); matmul(c.as_mut(), Accum::Replace, a, b, 1.0, par); c }
fn pick(c: &Mat<f64>, r: &[usize], k: &[usize]) -> Mat<f64> { Mat::from_fn(r.len(), k.len(), |i, j| c[(r[i], k[j])]) }
pub fn rows(a: &Mat<f64>, r: &[usize]) -> Mat<f64> { Mat::from_fn(r.len(), a.ncols(), |i, j| a[(r[i], j)]) }
pub fn cols(a: &Mat<f64>, k: &[usize]) -> Mat<f64> { Mat::from_fn(a.nrows(), k.len(), |i, j| a[(i, k[j])]) }
pub fn corr_rows(a: &Mat<f64>, b: &Mat<f64>) -> Vec<f64> {
    // rows are read from transposed copies (contiguous); the summation order is unchanged
    let g = a.ncols() as f64; let (at, bt) = (a.transpose().to_owned(), b.transpose().to_owned());
    (0..a.nrows()).map(|i| { let (mut sa, mut sb, mut saa, mut sbb, mut sab) = (0., 0., 0., 0., 0.); for j in 0..a.ncols() { let (x, y) = (at[(j, i)], bt[(j, i)]); sa += x; sb += y; saa += x * x; sbb += y * y; sab += x * y; } let d = ((saa - sa * sa / g) * (sbb - sb * sb / g)).sqrt(); if d > 0. { (sab - sa * sb / g) / d } else { 0. } }).collect()
}
pub fn med(v: &[f64]) -> f64 { let mut v: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect(); if v.is_empty() { return f64::NAN; } v.sort_by(|a, b| a.total_cmp(b)); let n = v.len(); if n % 2 == 1 { v[n / 2] } else { 0.5 * (v[n / 2 - 1] + v[n / 2]) } }
/// top-k eigenvectors of A^T A / n by subspace iteration, without forming the Gram matrix
pub fn topk(a: &Mat<f64>, k: usize, par: Par) -> Mat<f64> {
    let n = a.ncols(); let m = (k + 20).min(n).min(a.nrows()); let mut st = 7u64; let mut q = Mat::from_fn(n, m, |_, _| { (sm(&mut st) as f64 / u64::MAX as f64) - 0.5 });
    for _ in 0..25 { let y = mul(a.as_ref(), q.as_ref(), par); q = mul(a.transpose(), y.as_ref(), par).qr().compute_thin_Q(); }
    let y = mul(a.as_ref(), q.as_ref(), par); let b = mul(y.transpose(), y.as_ref(), par); let e = b.self_adjoint_eigen(Side::Lower).unwrap(); let u = e.U();
    let mut w: Vec<(f64, usize)> = (0..m).map(|i| (e.S()[i], i)).collect(); w.sort_by(|a, b| b.0.total_cmp(&a.0));
    let r = Mat::from_fn(m, k.min(m), |i, j| u[(i, w[j].1)]); mul(q.as_ref(), r.as_ref(), par)
}
pub fn topk_sym(c: &Mat<f64>, k: usize) -> Mat<f64> { let n = c.nrows(); let e = c.self_adjoint_eigen(Side::Lower).unwrap(); let u = e.U(); let mut w: Vec<(f64, usize)> = (0..n).map(|i| (e.S()[i], i)).collect(); w.sort_by(|a, b| b.0.total_cmp(&a.0)); Mat::from_fn(n, k.min(n), |i, j| u[(i, w[j].1)]) }
pub fn sm(s: &mut u64) -> u64 { *s = s.wrapping_add(0x9E3779B97F4A7C15); let mut z = *s; z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9); z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB); z ^ (z >> 31) }
pub fn shuffle<T>(v: &mut [T], s: &mut u64) { for i in (1..v.len()).rev() { let j = (sm(s) % (i as u64 + 1)) as usize; v.swap(i, j); } }
/// greedy MMSE on a signal covariance given by its entries (row-wise), unit noise, single precision
pub fn greedy(mut r: Vec<f32>, n: usize, k: usize) -> Vec<usize> {
    let mut s = vec![]; let mut used = vec![false; n];
    for _ in 0..k {
        let g: Vec<f32> = r.par_chunks(n).enumerate().map(|(i, row)| if used[i] { -1. } else { row.iter().map(|x| x * x).sum::<f32>() / (row[i].max(1e-9) + 1.) }).collect();
        let b = (0..n).max_by(|&a, &b| g[a].total_cmp(&g[b])).unwrap(); used[b] = true; s.push(b);
        let v: Vec<f32> = r[b * n..(b + 1) * n].to_vec(); let d = v[b].max(1e-9) + 1.;
        r.par_chunks_mut(n).enumerate().for_each(|(i, row)| { let f = v[i] / d; for (x, y) in row.iter_mut().zip(&v) { *x -= f * y; } });
    } s
}
fn gram(a: &Mat<f64>, par: Par) -> Mat<f64> { let mut g = mul(a.transpose(), a.as_ref(), par); let n = a.nrows() as f64; let m = g.ncols(); for j in 0..m { for i in 0..m { g[(i, j)] /= n; } } g }
pub fn resid(y: &Mat<f64>, q: &Mat<f64>) -> Mat<f64> { let t = mul(y.as_ref(), q.as_ref(), Par::Seq); let b = mul(t.as_ref(), q.transpose(), Par::Seq); y - b }
/// row access through a transposed copy: x[(i, j)] reads the contiguous column i of the copy
pub struct Tr(Mat<f64>);
impl Tr { pub fn new(m: &Mat<f64>) -> Self { Tr(m.transpose().to_owned()) } fn nrows(&self) -> usize { self.0.ncols() } fn ncols(&self) -> usize { self.0.nrows() } }
impl std::ops::Index<(usize, usize)> for Tr { type Output = f64; #[inline] fn index(&self, (i, j): (usize, usize)) -> &f64 { &self.0[(j, i)] } }
/// DE calls: direct call count per perturbation
pub fn de(a: &Mat<f64>, b: &Mat<f64>, y: &Mat<f64>) -> (usize, usize, usize, usize) { de_tr(&Tr::new(a), &Tr::new(b), y) }
/// de() with the two measured halves already transposed (shared across predictions)
pub fn de_tr(a: &Tr, b: &Tr, y: &Mat<f64>) -> (usize, usize, usize, usize) {
    let (mut tot, mut hit, mut opp, mut calls) = (0, 0, 0, 0); let y = Tr::new(y);
    for i in 0..a.nrows() { let g = a.ncols(); let n = (0..g).filter(|&j| a[(i, j)].abs() > 4.).count(); tot += (0..g).filter(|&j| b[(i, j)].abs() > 4.).count(); if n == 0 { continue; }
        let mut ix: Vec<usize> = (0..g).collect(); if n < g { ix.select_nth_unstable_by(n - 1, |&p, &q| y[(i, q)].abs().total_cmp(&y[(i, p)].abs())); }
        for &j in &ix[..n] { let same = y[(i, j)] * b[(i, j)] > 0.; if !same { opp += 1; } else if b[(i, j)].abs() > 4. { hit += 1; } } calls += n; }
    (tot, hit, opp, calls)
}
/// sign check of DE calls: among calls whose second-half value is clear (|z| > 3), and the same for the measured first half (replicate floor)
pub fn de_sign(a: &Mat<f64>, b: &Mat<f64>, y: &Mat<f64>) -> (usize, usize, usize, usize, usize) { de_sign_tr(&Tr::new(a), &Tr::new(b), y) }
/// de_sign() with the two measured halves already transposed
pub fn de_sign_tr(a: &Tr, b: &Tr, y: &Mat<f64>) -> (usize, usize, usize, usize, usize) {
    let (mut cc, mut co, mut rc, mut ro, mut ra) = (0, 0, 0, 0, 0); let y = Tr::new(y);
    for i in 0..a.nrows() { let g = a.ncols(); let n = (0..g).filter(|&j| a[(i, j)].abs() > 4.).count(); if n == 0 { continue; }
        let mut ix: Vec<usize> = (0..g).collect(); if n < g { ix.select_nth_unstable_by(n - 1, |&p, &q| y[(i, q)].abs().total_cmp(&y[(i, p)].abs())); }
        for &j in &ix[..n] { if b[(i, j)].abs() > 3. { cc += 1; if y[(i, j)] * b[(i, j)] < 0. { co += 1; } } }
        for j in 0..g { if a[(i, j)].abs() > 4. { ra += 1; if b[(i, j)].abs() > 3. { rc += 1; if a[(i, j)] * b[(i, j)] < 0. { ro += 1; } } } } }
    let _ = ra; (cc, co, rc, ro, ra)
}
const LAM: [f64; 7] = [0., 0.1, 0.3, 0.5, 0.7, 0.9, 1.]; const ALP: [f64; 4] = [0.1, 0.3, 1., 3.];
#[allow(clippy::too_many_arguments)]
pub fn target(name: &str, t: &Prof, rg: &[String], ck0: &Mat<f64>, panel: &[String], l1000: &[String], reps: usize, par: Par, dir: &str, maxp: usize) -> Result<()> {
    let t0 = std::time::Instant::now();
    let gi: HashMap<&str, usize> = t.genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
    let rc: Vec<usize> = (0..rg.len()).filter(|&j| gi.contains_key(rg[j].as_str())).collect(); let g: Vec<&str> = rc.iter().map(|&j| rg[j].as_str()).collect(); let ng = g.len();
    let mut st = 11u64; let mut sel: Vec<usize> = (0..t.perts.len()).collect(); if sel.len() > maxp { shuffle(&mut sel, &mut st); sel.truncate(maxp); sel.sort(); }
    let lay = |k: usize| Mat::from_fn(sel.len(), ng, |i, j| t.layers[k][sel[i] * t.genes.len() + gi[g[j]]] as f64); let (a, b) = (lay(0), lay(1));
    let perts: Vec<&str> = sel.iter().map(|&i| t.perts[i].as_str()).collect(); let n = perts.len();
    let pos: HashMap<&str, usize> = g.iter().enumerate().map(|(i, x)| (*x, i)).collect();
    let sk: Vec<usize> = panel.iter().filter_map(|x| pos.get(x.as_str()).copied()).collect(); let lm: Vec<usize> = l1000.iter().filter_map(|x| pos.get(x.as_str()).copied()).collect();
    // evaluation genes are fixed for a target: genes outside the K562 panel
    let inp: HashSet<usize> = sk.iter().copied().collect(); let u: Vec<usize> = (0..ng).filter(|j| !inp.contains(j)).collect();
    let vt = topk(&a, 10, par); let qg = { let m = Mat::from_fn(u.len(), 10, |i, j| vt[(u[i], j)]); m.qr().compute_thin_Q() };
    let (au, bu) = (cols(&a, &u), cols(&b, &u)); let (ra, rb) = (resid(&au, &qg), resid(&bu, &qg)); let half = corr_rows(&au, &bu); let second = corr_rows(&ra, &rb);
    let resp: Vec<bool> = half.iter().map(|&r| r >= 0.2).collect(); let nresp = resp.iter().filter(|&&x| x).count();
    // screen-level alignment statistics that need the panel alone (input half)
    let rs: Vec<usize> = sk.iter().map(|&j| rc[j]).collect(); let ru: Vec<usize> = u.iter().map(|&j| rc[j]).collect(); let kss = pick(ck0, &rs, &rs); let ksu = pick(ck0, &rs, &ru); let tk = (rc.iter().map(|&j| ck0[(j, j)]).sum::<f64>()).max(1e-9);
    let vk = topk_sym(&kss, 160); let ap = cols(&a, &sk); let pj = mul(ap.as_ref(), vk.as_ref(), par);
    let oor: Vec<f64> = (0..n).map(|i| { let s: f64 = (0..sk.len()).map(|j| ap[(i, j)].powi(2)).sum(); let p: f64 = (0..vk.ncols()).map(|j| pj[(i, j)].powi(2)).sum(); 1. - p / s }).collect();
    let ckn = kss.clone(); let cpn = gram(&ap, par); let (mut xy, mut xx, mut yy) = (0., 0., 0.); for i in 0..sk.len() { for j in 0..i { let (x, y) = (ckn[(i, j)], cpn[(i, j)]); xy += x * y; xx += x * x; yy += y * y; } } let align = xy / (xx * yy).sqrt();
    // GROUPS=file: the split unit is the group of functionally related targets (CORUM complex or correlated profiles), not the target
    let grp: HashMap<String, String> = std::env::var("GROUPS").ok().map(|f| std::fs::read_to_string(f).unwrap().lines().map(|l| { let x: Vec<&str> = l.split('\t').collect(); (x[0].to_string(), format!("g{}", x[1])) }).collect()).unwrap_or_default();
    let tok0 = |p: &str| -> Vec<String> { if name == "K562_CRISPRa" { p.split('_').filter(|x| *x != "control").map(String::from).collect() } else { vec![p.split('|').next().unwrap().to_string()] } };
    let tok = |p: &str| -> Vec<String> { tok0(p).into_iter().map(|x| grp.get(&x).cloned().unwrap_or(x)).collect() };
    let mut f = std::fs::File::create(format!("{dir}/{name}.curve.tsv"))?; writeln!(f, "screen\trep\tn_pilot\tmethod\tlambda\talpha\tn_test\tn_resp\tspec_r\tsecond_r\tratio\ttotal_r\trecall\topp\twin_vs_k562\tp_vs_k562")?;
    let mut f2 = std::fs::File::create(format!("{dir}/{name}.newpanel.tsv"))?;
    let mut fp = std::fs::File::create(format!("{dir}/{name}.perts.tsv"))?; writeln!(fp, "rep\tn_pilot\tmethod\tpert\tspec_r\tsecond_r")?;
    for rep in 0..reps {
        let mut s = 100 + rep as u64; let mut gs: Vec<String> = perts.iter().flat_map(|p| tok(p)).collect::<HashSet<_>>().into_iter().collect(); gs.sort(); shuffle(&mut gs, &mut s);
        let tg: HashSet<String> = gs[..(gs.len() * 3 / 10).max(1)].iter().cloned().collect();
        let test: Vec<usize> = (0..n).filter(|&i| tok(perts[i]).iter().all(|x| tg.contains(x))).collect(); let mut pool: Vec<usize> = (0..n).filter(|&i| tok(perts[i]).iter().all(|x| !tg.contains(x))).collect();
        shuffle(&mut pool, &mut s);
        let te: Vec<usize> = test.iter().copied().filter(|&i| resp[i]).collect(); if te.len() < 5 { writeln!(f, "{name}\t{rep}\t-1\tunderpowered\t\t\t{}\t{}\t\t\t\t\t\t\t\t", test.len(), te.len())?; continue; }
        let (xa, xb, xr) = (rows(&au, &test), rows(&bu, &test), rows(&rb, &te)); let at = rows(&a, &test); let teu: Vec<usize> = te.iter().map(|i| test.iter().position(|x| x == i).unwrap()).collect(); let sec: Vec<f64> = te.iter().map(|&i| second[i]).collect();
        let base: Option<Vec<f64>>;
        let mut emit = |np: usize, m: &str, l: f64, al: f64, y: &Mat<f64>, base: Option<&Vec<f64>>| -> Result<Vec<f64>> {
            let yr = resid(&rows(y, &teu), &qg); let sp = corr_rows(&yr, &xr); let tr = corr_rows(&rows(y, &teu), &rows(&bu, &te)); let (tot, hit, opp, calls) = de(&xa, &xb, y); let rat: Vec<f64> = sp.iter().zip(&sec).map(|(x, y)| x / y).collect();
            let (w, p) = base.map_or((f64::NAN, f64::NAN), |b| { let d: Vec<f64> = sp.iter().zip(b).map(|(x, y)| x - y).collect(); (d.iter().filter(|x| **x > 0.).count() as f64 / d.len() as f64, wilcoxon(&d)) });
            writeln!(f, "{name}\t{rep}\t{np}\t{m}\t{l}\t{al}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{w:.3}\t{p:.3e}", test.len(), te.len(), med(&sp), med(&sec), med(&rat), med(&tr), hit as f64 / tot.max(1) as f64, opp as f64 / calls.max(1) as f64)?;
            for (k, &i) in te.iter().enumerate() { writeln!(fp, "{rep}\t{np}\t{m}\t{}\t{:.5}\t{:.5}", perts[i], sp[k], sec[k])?; }
            Ok(sp) };
        let k562 = |sp: &[usize], x: &Mat<f64>| -> Mat<f64> { let r: Vec<usize> = sp.iter().map(|&j| rc[j]).collect(); apply(pick(ck0, &r, &r), &pick(ck0, &r, &ru), 1., &cols(x, sp), par) };
        // evaluation is restricted to genes outside the K562 panel; a panel gene of another panel is predicted from its own measurement only through the ridge map
        base = Some(emit(0, "k562", 1., 1., &k562(&sk, &at), None)?); emit(0, "direct", 0., 0., &xa, base.as_ref())?;
        let lsub: Vec<usize> = lm.iter().copied().take(sk.len()).collect(); let _ = emit(0, "k562_L1000", 1., 1., &k562(&lsub, &at), base.as_ref())?;
        let mut sizes: Vec<usize> = [25, 50, 100, 200, 400, 800, 1600].into_iter().filter(|&x| x < pool.len()).collect(); sizes.push(pool.len());
        for np in sizes {
            let pl = &pool[..np]; let pa = rows(&a, pl); let pb = rows(&b, pl); let full = Mat::from_fn(np, ng, |i, j| (pa[(i, j)] + pb[(i, j)]) / 2f64.sqrt());
            let (fs, fu) = (cols(&full, &sk), cols(&full, &u)); let sq: Vec<f64> = (0..np).map(|i| (0..ng).map(|j| full[(i, j)].powi(2)).sum()).collect();
            let (pas, pu) = (cols(&pa, &sk), resid(&cols(&pb, &u), &qg));
            let folds: Vec<usize> = { let mut k: Vec<String> = pl.iter().map(|&i| tok(perts[i])[0].clone()).collect::<HashSet<_>>().into_iter().collect(); k.sort(); let m: HashMap<String, usize> = k.into_iter().enumerate().map(|(i, x)| (x, i % 5)).collect(); pl.iter().map(|&i| m[&tok(perts[i])[0]]).collect() };
            // pilot covariance blocks (panel x panel, panel x other genes) of a set of pilot rows, scaled trace of the signal
            let block = |r: &[usize]| { let (x, y) = (rows(&fs, r), rows(&fu, r)); let m = r.len() as f64; let (mut p, mut q) = (mul(x.transpose(), x.as_ref(), Par::Seq), mul(x.transpose(), y.as_ref(), Par::Seq)); for v in p.col_iter_mut() { for z in v.iter_mut() { *z /= m; } } for v in q.col_iter_mut() { for z in v.iter_mut() { *z /= m; } } let tp = (r.iter().map(|&i| sq[i]).sum::<f64>() / m).max(1e-9); (p, q, tp) };
            let comb = |p: &Mat<f64>, q: &Mat<f64>, tp: f64, l: f64| { let f = l * tp / tk; let g = 1. - l; (Mat::from_fn(p.nrows(), p.nrows(), |i, j| f * kss[(i, j)] + g * p[(i, j)]), Mat::from_fn(q.nrows(), q.ncols(), |i, j| f * ksu[(i, j)] + g * q[(i, j)])) };
            let nq = LAM.len() * ALP.len();
            let jobs: Vec<(usize, usize)> = (0..5).flat_map(|f| (0..=LAM.len()).map(move |l| (f, l))).collect();
            let blocks: Vec<Option<(Vec<usize>, (Mat<f64>, Mat<f64>, f64))>> = (0..5).into_par_iter().map(|fd| { let tr: Vec<usize> = (0..np).filter(|&i| folds[i] != fd).collect(); let ho: Vec<usize> = (0..np).filter(|&i| folds[i] == fd).collect(); if tr.len() < 5 || ho.is_empty() { None } else { Some((ho, block(&tr))) } }).collect();
            let parts: Vec<Vec<f64>> = jobs.par_iter().map(|&(fd, li)| { let mut sc = vec![0.; nq + 1]; let Some((ho, (p, q, tp))) = &blocks[fd] else { return sc };
                let (hx, hy) = (rows(&pas, ho), rows(&pu, ho));
                if li == LAM.len() { sc[nq] = path(&kss, &ksu, &[1.], &hx, &hy, &qg)[0]; } else { let (c, d) = comb(p, q, *tp, LAM[li]); for (k, v) in path(&c, &d, &ALP, &hx, &hy, &qg).into_iter().enumerate() { sc[li * ALP.len() + k] = v; } } sc }).collect();
            let mut score = vec![0f64; nq + 1]; for p in &parts { for q in 0..=nq { score[q] += p[q]; } }
            let best = (0..score.len()).max_by(|&x, &y| score[x].total_cmp(&score[y])).unwrap(); let bl0 = (0..ALP.len()).max_by(|&x, &y| score[x].total_cmp(&score[y])).unwrap();
            let all: Vec<usize> = (0..np).collect(); let (p, q, tp) = block(&all); let xs = cols(&at, &sk);
            let pr = |l: f64, al: f64| { let (c, d) = comb(&p, &q, tp, l); apply(c, &d, al, &xs, par) };
            let k1 = nq - ALP.len(); let bt = (k1..nq).max_by(|&x, &y| score[x].total_cmp(&score[y])).unwrap() - k1;
            emit(np, "k562_tuned", 1., ALP[bt], &pr(1., ALP[bt]), base.as_ref())?;
            emit(np, "pilot_only", 0., ALP[bl0], &pr(0., ALP[bl0]), base.as_ref())?;
            let (bl, ba, y) = if best == nq { (1., 1., k562(&sk, &at)) } else { let (l, al) = (LAM[best / ALP.len()], ALP[best % ALP.len()]); (l, al, pr(l, al)) };
            emit(np, "adaptive", bl, ba, &y, base.as_ref())?;
            if np == 100 || np == pool.len() {
                let l = bl.min(0.9); let f = (l * tp / tk) as f32; let gg = (1. - l) as f32; let m = np as f32; let ff: Vec<f32> = (0..ng * np).map(|k| full[(k % np, k / np)] as f32).collect();
                let mut r = vec![0f32; ng * ng]; r.par_chunks_mut(ng).enumerate().for_each(|(i, row)| { let x = &ff[i * np..(i + 1) * np]; for j in 0..ng { let d = if i == j { 1. } else { 0. }; let y = &ff[j * np..(j + 1) * np]; let s: f32 = x.iter().zip(y).map(|(a, b)| a * b).sum(); row[j] = f * ck0[(rc[i], rc[j])] as f32 + gg * s / m - d; } });
                let sn = greedy(r, ng, sk.len()); let nov = sn.iter().filter(|j| !inp.contains(j)).count(); let un: Vec<usize> = u.iter().copied().filter(|j| !sn.contains(j)).collect();
                let q2 = { let m = Mat::from_fn(un.len(), 10, |i, j| vt[(un[i], j)]); m.qr().compute_thin_Q() }; let tt = resid(&rows(&cols(&b, &un), &te), &q2); let xt = rows(&a, &te);
                let f1 = |sp: &[usize], l: f64, al: f64| { let (x, y) = (cols(&full, sp), cols(&full, &un)); let rp: Vec<usize> = sp.iter().map(|&j| rc[j]).collect(); let rn: Vec<usize> = un.iter().map(|&j| rc[j]).collect(); let (f, g, m) = (l * tp / tk, 1. - l, np as f64); let (pp, qq) = (mul(x.transpose(), x.as_ref(), par), mul(x.transpose(), y.as_ref(), par)); let (k1, k2) = (pick(ck0, &rp, &rp), pick(ck0, &rp, &rn));
                    let c = Mat::from_fn(sp.len(), sp.len(), |i, j| f * k1[(i, j)] + g * pp[(i, j)] / m); let d = Mat::from_fn(sp.len(), un.len(), |i, j| f * k2[(i, j)] + g * qq[(i, j)] / m); corr_rows(&resid(&apply(c, &d, al, &cols(&xt, sp), par), &q2), &tt) };
                let (x1, x2) = (f1(&sn, l, ba), f1(&sk, l, ba)); let d: Vec<f64> = x1.iter().zip(&x2).map(|(a, b)| a - b).collect();
                writeln!(f2, "{name}\t{rep}\t{np}\tnewpanel_common\t{l}\t{ba}\t{}\t{}\t{:.4}\t{:.4}\t{nov}\t{:.3}\t{:.3e}", test.len(), te.len(), med(&x1), med(&x2), d.iter().filter(|x| **x > 0.).count() as f64 / d.len() as f64, wilcoxon(&d))?; }
        }
        eprintln!("{name} rep {rep} done {:.0}s", t0.elapsed().as_secs_f64());
    }
    std::fs::write(format!("{dir}/{name}.screen.tsv"), format!("screen\tperts\tgenes\tpanel\tresp\tmed_half\tmed_second\toor\talign\n{name}\t{n}\t{ng}\t{}\t{nresp}\t{:.4}\t{:.4}\t{:.4}\t{align:.4}\n", sk.len(), med(&half), med(&second), med(&oor)))?;
    Ok(())
}
/// prediction X (C_SS + alpha tr I)^-1 C_SU, solving for the few rows of X instead of the many genes when that is smaller
pub fn apply(mut k: Mat<f64>, csu: &Mat<f64>, al: f64, x: &Mat<f64>, par: Par) -> Mat<f64> {
    let n = k.nrows(); let tr = (0..n).map(|i| k[(i, i)]).sum::<f64>() / n as f64; for i in 0..n { k[(i, i)] += al * tr; }
    // a small product stays on the calling thread (same result: the product does not depend on the thread count)
    let par = if (x.nrows() * n) as f64 * csu.ncols() as f64 <= 1e8 { Par::Seq } else { par };
    let w = k.llt(Side::Lower).unwrap().solve(x.transpose().to_owned()); mul(w.transpose(), csu.as_ref(), par)
}
/// sum over held-out rows of the correlation of the specific response, for a path of ridge penalties, from one eigendecomposition.
/// Predictions are never formed: the correlation needs only T M Y^T, T M M^T T^T and T M 1.
pub fn path(c: &Mat<f64>, csu: &Mat<f64>, al: &[f64], hx: &Mat<f64>, hy: &Mat<f64>, qg: &Mat<f64>) -> Vec<f64> {
    let k = c.nrows(); let g = csu.ncols() as f64; let e = c.self_adjoint_eigen(Side::Lower).unwrap(); let tr = (0..k).map(|i| c[(i, i)]).sum::<f64>() / k as f64;
    let m = mul(e.U().transpose(), csu.as_ref(), Par::Seq); let t = mul(hx.as_ref(), e.U(), Par::Seq); let mq = mul(m.as_ref(), qg.as_ref(), Par::Seq);
    // (I - qq^T) is a projection, applied through M: Mr = M - (M q) q^T
    let mut mm = mul(m.as_ref(), m.transpose(), Par::Seq); let a = mul(mq.as_ref(), mq.transpose(), Par::Seq); mm -= &a;
    let my = mul(m.as_ref(), hy.transpose(), Par::Seq); // hy is already a residual
    let qs: Vec<f64> = (0..qg.ncols()).map(|j| (0..qg.nrows()).map(|i| qg[(i, j)]).sum()).collect();
    let m1: Vec<f64> = (0..k).map(|i| (0..csu.ncols()).map(|j| m[(i, j)]).sum::<f64>() - (0..qs.len()).map(|j| mq[(i, j)] * qs[j]).sum::<f64>()).collect();
    let ys: Vec<(f64, f64)> = (0..hy.nrows()).map(|i| { let (mut s, mut q) = (0., 0.); for j in 0..hy.ncols() { s += hy[(i, j)]; q += hy[(i, j)].powi(2); } (s, q) }).collect();
    al.iter().map(|&al| { let td = Mat::from_fn(t.nrows(), k, |i, j| t[(i, j)] / (e.S()[j] + al * tr)); let tm = mul(td.as_ref(), mm.as_ref(), Par::Seq);
        (0..t.nrows()).map(|i| { let (mut pp, mut py, mut ps) = (0., 0., 0.); for j in 0..k { pp += tm[(i, j)] * td[(i, j)]; py += td[(i, j)] * my[(j, i)]; ps += td[(i, j)] * m1[j]; } let d = ((pp - ps * ps / g) * (ys[i].1 - ys[i].0.powi(2) / g)).sqrt(); if d > 0. { (py - ps * ys[i].0 / g) / d } else { 0. } }).sum() }).collect()
}
/// path() with the products over the genes supplied: gg = C_SU P C_SU^T, gy = C_SU Y^T (held-out residuals), g1 = C_SU P 1,
/// with P = I - q q^T and g the number of genes; ys holds the row sums and sums of squares of the held-out residuals.
#[allow(clippy::too_many_arguments)]
pub fn path_g(c: &Mat<f64>, gg: &Mat<f64>, gy: &Mat<f64>, g1: &[f64], g: f64, al: &[f64], hx: &Mat<f64>, ys: &[(f64, f64)]) -> Vec<f64> {
    // one Cholesky solve per penalty: Z = (C + alpha tr I)^-1 X^T, then the quadratic forms Z^T G Z, Z^T C_SU Y^T and Z^T C_SU P 1
    let k = c.nrows(); let tr = (0..k).map(|i| c[(i, i)]).sum::<f64>() / k as f64; let xt = hx.transpose().to_owned();
    al.iter().map(|&al| { let mut ck = c.clone(); for i in 0..k { ck[(i, i)] += al * tr; } let z = ck.llt(Side::Lower).unwrap().solve(xt.clone()); let gz = mul(gg.as_ref(), z.as_ref(), Par::Seq);
        (0..z.ncols()).map(|i| { let (mut pp, mut py, mut ps) = (0., 0., 0.); for j in 0..k { pp += gz[(j, i)] * z[(j, i)]; py += z[(j, i)] * gy[(j, i)]; ps += z[(j, i)] * g1[j]; } let d = ((pp - ps * ps / g) * (ys[i].1 - ys[i].0.powi(2) / g)).sqrt(); if d > 0. { (py - ps * ys[i].0 / g) / d } else { 0. } }).sum() }).collect()
}
/// gene-side pieces of a k x G matrix M for path_g: (M q, M P M^T, M P 1)
pub fn gene_side(m: &Mat<f64>, qg: &Mat<f64>, qs: &[f64]) -> (Mat<f64>, Mat<f64>, Vec<f64>) {
    let mq = mul(m.as_ref(), qg.as_ref(), Par::Seq); let mut mm = mul(m.as_ref(), m.transpose(), Par::Seq); mm -= &mul(mq.as_ref(), mq.transpose(), Par::Seq);
    let m1: Vec<f64> = (0..m.nrows()).map(|i| (0..m.ncols()).map(|j| m[(i, j)]).sum::<f64>() - (0..qs.len()).map(|j| mq[(i, j)] * qs[j]).sum::<f64>()).collect();
    (mq, mm, m1)
}
pub fn wilcoxon(d: &[f64]) -> f64 { let mut v: Vec<f64> = d.iter().copied().filter(|x| *x != 0.).collect(); let n = v.len() as f64; if n < 5. { return f64::NAN; } v.sort_by(|a, b| a.abs().total_cmp(&b.abs())); let w: f64 = v.iter().enumerate().filter(|(_, x)| **x > 0.).map(|(i, _)| i as f64 + 1.).sum(); let m = n * (n + 1.) / 4.; let s = (n * (n + 1.) * (2. * n + 1.) / 24.).sqrt(); let z = ((w - m).abs() - 0.5).max(0.) / s; erfc(z / 2f64.sqrt()) }
fn erfc(x: f64) -> f64 { let t = 1. / (1. + 0.5 * x); t * (-x * x - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))))).exp() }
