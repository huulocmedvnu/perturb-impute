//! Treated patients as perturbations: dense gene x cell counts (stdin, tab separated, cell ids PATIENT_TIME_BARCODE)
//! -> per patient and time point, two halves of the cells, change from the baseline time point in noise units.
use anyhow::Result;
use std::collections::HashMap;
use std::io::{BufRead, Write};

pub fn run(universe: &str, base: &str, out: &str, min_cells: usize) -> Result<()> {
    let uni: std::collections::HashSet<String> = std::fs::read_to_string(universe)?.lines().map(String::from).collect();
    let stdin = std::io::stdin(); let mut rd = stdin.lock(); let mut line = String::new(); rd.read_line(&mut line)?;
    let cells: Vec<&str> = line.trim_end().split('\t').skip(1).collect();
    let mut gid: HashMap<String, usize> = HashMap::new(); let mut cnt: Vec<usize> = vec![]; let mut col: Vec<usize> = Vec::with_capacity(cells.len());
    for c in &cells { let mut it = c.split('_'); let k = format!("{}_{}", it.next().unwrap(), it.next().unwrap()); let n = gid.len(); let g = *gid.entry(k).or_insert(n); if g == cnt.len() { cnt.push(0); } col.push(2 * g + cnt[g] % 2); cnt[g] += 1; }
    let ng = gid.len(); let mut tot = vec![0f64; 2 * ng]; let mut genes: Vec<String> = vec![]; let mut sums: Vec<Vec<f64>> = vec![]; let mut buf = String::new();
    loop {
        buf.clear(); if rd.read_line(&mut buf)? == 0 { break; }
        let mut it = buf.trim_end().split('\t'); let name = it.next().unwrap().to_string(); let keep = uni.contains(&name); let mut s = vec![0f64; 2 * ng];
        for (k, v) in it.enumerate() { if v != "0" { let x: f64 = v.parse().unwrap_or(0.); tot[col[k]] += x; if keep { s[col[k]] += x; } } }
        if keep { genes.push(name); sums.push(s); }
    }
    let names: Vec<String> = { let mut v: Vec<(usize, String)> = gid.iter().map(|(k, &g)| (g, k.clone())).collect(); v.sort(); v.into_iter().map(|x| x.1).collect() };
    respond(&names, &cnt, &tot, &genes, &sums, base, out, min_cells)
}

/// groups named KEY_TIME (two halves each: sums[gene][2 g + h], tot[2 g + h], cnt[g] cells) -> responses against KEY_BASE
#[allow(clippy::too_many_arguments)]
pub fn respond(names: &[String], cnt: &[usize], tot: &[f64], genes: &[String], sums: &[Vec<f64>], base: &str, out: &str, min_cells: usize) -> Result<()> {
    let ng = names.len(); let gid: HashMap<String, usize> = names.iter().enumerate().map(|(i, k)| (k.clone(), i)).collect();
    // per group half: ln(counts per 10,000 + 0.01)
    let lg = |g: usize, h: usize, s: &[f64]| (s[2 * g + h] * 1e4 / tot[2 * g + h].max(1.) + 0.01).ln();
    let pos: HashMap<&str, usize> = names.iter().enumerate().map(|(i, k)| (k.as_str(), i)).collect();
    // responses: patient p at a later time point against the same patient at the baseline, half by half
    let mut perts: Vec<(String, usize, usize, usize)> = vec![];
    for (k, &g) in &gid { let (p, t) = k.rsplit_once('_').unwrap(); if t == base { continue; } if let Some(&b) = pos.get(format!("{p}_{base}").as_str()) {
        let n = (cnt[g] / 2).min(cnt[b] / 2); if n >= min_cells { perts.push((format!("{p}|{t}"), g, b, n)); } } }
    perts.sort();
    // genes expressed at baseline (mean >= 0.05 per 10,000 over baseline groups)
    let bg: Vec<usize> = names.iter().enumerate().filter(|(_, k)| k.ends_with(&format!("_{base}"))).map(|(i, _)| i).collect();
    let kg: Vec<usize> = (0..genes.len()).filter(|&j| { let m = bg.iter().map(|&g| (sums[j][2 * g] + sums[j][2 * g + 1]) * 1e4 / (tot[2 * g] + tot[2 * g + 1]).max(1.)).sum::<f64>() / bg.len().max(1) as f64; m >= 0.05 }).collect();
    let np = perts.len(); let mut r = vec![vec![0f64; np * kg.len()]; 2];
    for (i, (_, g, b, _)) in perts.iter().enumerate() { for (c, &j) in kg.iter().enumerate() { for h in 0..2 { r[h][i * kg.len() + c] = lg(*g, h, &sums[j]) - lg(*b, h, &sums[j]); } } }
    // noise unit per gene from the disagreement of the halves
    for c in 0..kg.len() { let v = (0..np).map(|i| (r[0][i * kg.len() + c] - r[1][i * kg.len() + c]).powi(2) / 2.).sum::<f64>() / np.max(1) as f64; let sd = v.sqrt().max(1e-6); for h in 0..2 { for i in 0..np { r[h][i * kg.len() + c] /= sd; } } }
    let z: Vec<f32> = r.iter().flatten().map(|&x| x as f32).collect();
    std::fs::write(format!("{out}.z.f32"), bytemuck::cast_slice(&z))?;
    std::fs::write(format!("{out}.genes.tsv"), format!("gene\n{}\n", kg.iter().map(|&j| genes[j].as_str()).collect::<Vec<_>>().join("\n")))?;
    let mut f = std::fs::File::create(format!("{out}.meta.tsv"))?; writeln!(f, "pert\tn")?; for p in &perts { writeln!(f, "{}\t{}", p.0, p.3)?; }
    eprintln!("groups {ng} perturbations {np} genes {}", kg.len()); Ok(())
}

/// Luoma et al. PBMC: 10x h5 files multiplexed by patient (file names list the patients) and a cell table
/// (barcode_patient_stage, patient, stage, ..., cell type). Groups: patient|cell type at each stage, two halves.
pub fn luoma(meta: &str, h5s: &[String], universe: &str, base: &str, out: &str, min_cells: usize) -> Result<()> {
    use hdf5::types::FixedAscii;
    let uni: std::collections::HashSet<String> = std::fs::read_to_string(universe)?.lines().map(String::from).collect();
    let mut lab: HashMap<(String, String), (String, String)> = HashMap::new();
    for l in std::fs::read_to_string(meta)?.lines().skip(1) { let x: Vec<&str> = l.split('\t').collect(); let bc = x[0].split('_').next().unwrap().to_string(); lab.insert((bc, x[1].to_string()), (x[2].to_string(), x[5].replace(' ', "."))); }
    let mut gid: HashMap<String, usize> = HashMap::new(); let mut cnt: Vec<usize> = vec![]; let mut genes: Vec<String> = vec![]; let mut gpos: HashMap<String, usize> = HashMap::new();
    let mut sums: Vec<Vec<f64>> = vec![]; let mut tot: Vec<f64> = vec![];
    for h in h5s {
        let pts: Vec<String> = h.split('/').last().unwrap().split("matrix_").nth(1).unwrap().split("_GEX").next().unwrap().split('-').map(String::from).collect();
        let f = hdf5::File::open(h)?; let m = f.group("matrix")?;
        let bcs: Vec<String> = m.dataset("barcodes")?.read_1d::<FixedAscii<64>>()?.iter().map(|s| s.as_str().split('-').next().unwrap().to_string()).collect();
        let fe: Vec<String> = m.group("features")?.dataset("name")?.read_1d::<FixedAscii<64>>()?.iter().map(|s| s.as_str().to_string()).collect();
        let ptr: Vec<i64> = m.dataset("indptr")?.read_1d::<i64>()?.to_vec(); let idx: Vec<i64> = m.dataset("indices")?.read_1d::<i64>()?.to_vec(); let dat: Vec<f64> = m.dataset("data")?.read_1d::<f64>()?.to_vec();
        // features of the universe, first occurrence of a name
        let fmap: Vec<Option<usize>> = fe.iter().map(|n| if uni.contains(n) { let k = gpos.len(); Some(*gpos.entry(n.clone()).or_insert_with(|| { genes.push(n.clone()); for s in sums.iter_mut() { let _ = s; } k })) } else { None }).collect();
        for (c, bc) in bcs.iter().enumerate() {
            let hit = pts.iter().find_map(|p| lab.get(&(bc.clone(), p.clone())).map(|v| (p.clone(), v.clone()))); let Some((p, (st, ct))) = hit else { continue };
            let k = format!("{p}|{ct}_{st}"); let n = gid.len(); let g = *gid.entry(k).or_insert(n); if g == cnt.len() { cnt.push(0); tot.extend([0., 0.]); }
            let col = 2 * g + cnt[g] % 2; cnt[g] += 1;
            for e in ptr[c] as usize..ptr[c + 1] as usize { let j = idx[e] as usize; tot[col] += dat[e]; if let Some(gi) = fmap[j] { while sums.len() <= gi { sums.push(vec![]); } let s = &mut sums[gi]; if s.len() < tot.len() { s.resize(tot.len(), 0.); } s[col] += dat[e]; } }
        }
        eprintln!("{h}: groups {}", gid.len());
    }
    for s in sums.iter_mut() { s.resize(tot.len(), 0.); } while sums.len() < genes.len() { sums.push(vec![0.; tot.len()]); }
    let names: Vec<String> = { let mut v: Vec<(usize, String)> = gid.iter().map(|(k, &g)| (g, k.clone())).collect(); v.sort(); v.into_iter().map(|x| x.1).collect() };
    respond(&names, &cnt, &tot, &genes, &sums, base, out, min_cells)
}
