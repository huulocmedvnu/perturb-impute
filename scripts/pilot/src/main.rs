mod baseline; mod downstream; mod eval; mod findings; mod improve; mod nonlin; mod patient; mod panel; mod ingest; mod stream; mod tcell;
use anyhow::Result;
fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect(); let th: usize = std::env::var("RAYON_NUM_THREADS").ok().and_then(|x| x.parse().ok()).unwrap_or(48); let par = faer::Par::rayon(th);
    match a[1].as_str() {
        // ingest FILE MODE SPLIT STRATA SINGLE UNIVERSE OUT
        "ingest" => ingest::run(&a[2], &a[3], &a[4], &a[5], a[6] == "1", &a[7], &a[8], 50),
        // stream FILE SPLIT STRATA UNIVERSE OUT
        "stream" => stream::run(&a[2], &a[3], &a[4], &a[5], &a[6], 50),
        "tcell" => tcell::run(&a[2], &a[3], &a[4]),
        // patient UNIVERSE BASELINE_TIME OUT MIN_CELLS < dense counts
        "patient" => patient::run(&a[2], &a[3], &a[4], a[5].parse()?),
        // luoma META UNIVERSE BASELINE OUT MIN_CELLS H5...
        "luoma" => patient::luoma(&a[2], &a[7..], &a[3], &a[4], &a[5], a[6].parse()?),
        // eval REFDIR ZDIR OUT REPS MAXP names...  (name=prefix)
        "eval" => {
            let r = &a[2]; let rg = eval::col0(&format!("{r}/gwps.genes.tsv"))?; let np = eval::col0(&format!("{r}/gwps.meta.tsv"))?.len(); let raw = std::fs::read(format!("{r}/gwps.all.f32"))?; let g = rg.len();
            let z = faer::Mat::from_fn(np, g, |i, j| { let o = (i * g + j) * 4; f32::from_le_bytes([raw[o], raw[o + 1], raw[o + 2], raw[o + 3]]) as f64 });
            let mut ck = eval::mul(z.transpose(), z.as_ref(), par); for j in 0..g { for i in 0..g { ck[(i, j)] /= np as f64; } }
            let panel: Vec<String> = std::fs::read_to_string(format!("{r}/standard_500.tsv"))?.lines().skip(1).map(|l| l.split('\t').nth(1).unwrap().to_string()).collect();
            let l1: Vec<String> = std::fs::read_to_string(format!("{r}/l1000_landmarks.txt"))?.lines().map(|s| s.trim().to_string()).collect();
            std::fs::create_dir_all(&a[3])?; let reps: usize = a[4].parse()?; let maxp: usize = a[5].parse()?;
            for s in &a[6..] { let (n, p) = s.split_once('=').unwrap(); let t = eval::load(p, &format!("{p}.z.f32"))?; eval::target(n, &t, &rg, &ck, &panel, &l1, reps, par, &a[3], maxp)?; }
            Ok(())
        }
        // downstream DUMPDIR GENESETDIR OUTDIR screen ...  (complexes, gene set enrichment, regulators, patient pathways)
        "downstream" => downstream::run(&a[2], &a[3], &a[4], &a[5..]),
        // findings FINDINGS.tsv GENESETDIR DUMPDIR OUTDIR  (pre-specified published findings on the predicted profiles)
        "findings" => findings::run(&a[2], &a[3], &a[4], &a[5]),
        // improve REFDIR OUT REPS MAXP name=prefix ... (screen-specific atlases are excluded by name)
        "improve" => {
            let r = &a[2]; let rg = eval::col0(&format!("{r}/gwps.genes.tsv"))?; let gp = eval::col0(&format!("{r}/gwps.meta.tsv"))?; let raw = std::fs::read(format!("{r}/gwps.all.f32"))?; let z: Vec<f32> = raw.chunks_exact(4).map(|b| f32::from_le_bytes([b[0], b[1], b[2], b[3]])).collect();
            let panel: Vec<String> = std::fs::read_to_string(format!("{r}/standard_500.tsv"))?.lines().skip(1).map(|l| l.split('\t').nth(1).unwrap().to_string()).collect(); let g = rg.len();
            let ks: std::collections::HashMap<String, f64> = gp.iter().enumerate().map(|(i, p)| (p.clone(), z[i * g..(i + 1) * g].iter().map(|x| (*x as f64).powi(2)).sum())).collect();
            let mut raws = vec![improve::Raw { name: "K562".into(), z, perts: gp.clone(), genes: rg.clone() }];
            for n in ["rpe1", "hepg2", "jurkat", "hct116", "hek293t"] { let p = format!("{r}/m_{n}"); let t = eval::load(&p, &format!("{p}.z.f32"))?; let f: Vec<f32> = t.layers[0].iter().zip(&t.layers[1]).map(|(x, y)| (x + y) / 2f32.sqrt()).collect(); raws.push(improve::Raw { name: n.into(), z: f, perts: t.perts.clone(), genes: t.genes.clone() }); }
            std::fs::create_dir_all(&a[3])?; let reps: usize = a[4].parse()?; let maxp: usize = a[5].parse()?;
            // PANELDIR: the panel of each screen from DIR/NAME.tsv; evaluation genes are the genes outside that panel
            let pdir = std::env::var("PANELDIR").ok();
            for s in &a[6..] { let (n, p) = s.split_once('=').unwrap(); let t = eval::load(p, &format!("{p}.z.f32"))?; let nl = n.to_lowercase(); let use_: Vec<&improve::Raw> = raws.iter().filter(|x| !nl.contains(&x.name.to_lowercase())).collect(); // leave cell type out, as in panel selection
                let own: Vec<String> = match &pdir { Some(d) => std::fs::read_to_string(format!("{d}/{n}.tsv"))?.lines().skip(1).map(|l| l.split('\t').nth(1).unwrap().to_string()).collect(), None => panel.clone() };
                let old: Option<(&[String], &improve::Raw)> = None; improve::run(n, &t, &rg, &use_, &own, old, &ks, reps, par, &a[3], maxp)?; }
            Ok(())
        }
        // panel REFDIR OUT MAXP name=prefix ...  (panels on several atlases, leave cell type out)
        "panel" | "ptest" => { use rayon::prelude::*;
            let r = &a[2]; let rg = eval::col0(&format!("{r}/gwps.genes.tsv"))?; let np = eval::col0(&format!("{r}/gwps.meta.tsv"))?.len(); let t0 = std::time::Instant::now();
            let mut ops = { let raw = std::fs::read(format!("{r}/gwps.all.f32"))?; let z: Vec<f32> = raw.chunks_exact(4).map(|b| f32::from_le_bytes([b[0], b[1], b[2], b[3]])).collect(); vec![panel::Op::new("k562", &z, np, &rg, &rg, par)] };
            for n in ["rpe1", "hepg2", "jurkat", "hct116", "hek293t"] { let p = format!("{r}/m_{n}"); let t = eval::load(&p, &format!("{p}.z.f32"))?; let f: Vec<f32> = t.layers[0].iter().zip(&t.layers[1]).map(|(x, y)| (x + y) / 2f32.sqrt()).collect(); ops.push(panel::Op::new(n, &f, t.perts.len(), &t.genes, &rg, par)); }
            eprintln!("atlases {:.0}s", t0.elapsed().as_secs_f64());
            if a[1] == "ptest" {
                // equivalence with the dense greedy of eval.rs on one atlas held as a Gram matrix and one held as profiles
                for o in [0usize, 1] { let g = rg.len(); let mut d = vec![0f32; g * g]; let e: Vec<f64> = (0..g).map(|j| { let mut x = vec![0f64; g]; x[j] = 1.; x }).flat_map(|x| ops[o].sapply_pub(&x)).collect(); for i in 0..g * g { d[i] = e[i] as f32; }
                    let k = 40; let x = eval::greedy(d, g, k); let y = panel::greedy_multi(&[&ops[o]], k, false, false, None, None); println!("{} dense {:?}\n{} factor {:?}\nsame {}", ops[o].name, &x[..10], ops[o].name, &y[..10], x == y); }
                // specific objective against a dense reference: gain_j = ||P R e_j||^2 / (R_jj + 1)
                for o in [0usize, 1] { ops[o].programs(); let g = rg.len(); let k = 30;
                    let mut rr: Vec<Vec<f64>> = (0..g).map(|j| { let mut x = vec![0f64; g]; x[j] = 1.; ops[o].sapply_pub(&x) }).collect();
                    let mut aa: Vec<Vec<f64>> = rr.iter().map(|c| ops[o].proj_pub(c)).collect(); let mut used = vec![false; g]; let mut x = vec![];
                    for _ in 0..k { let b = (0..g).filter(|&j| !used[j]).max_by(|&i, &j| { let f = |j: usize| aa[j].iter().map(|v| v * v).sum::<f64>() / (rr[j][j] + 1.); f(i).total_cmp(&f(j)) }).unwrap(); used[b] = true; x.push(b);
                        let r = rr[b].clone(); let pr = aa[b].clone(); let den = r[b] + 1.;
                        rr.par_iter_mut().enumerate().for_each(|(j, c)| { let f = r[j] / den; for (v, w) in c.iter_mut().zip(&r) { *v -= f * w; } });
                        aa.par_iter_mut().enumerate().for_each(|(j, c)| { let f = r[j] / den; for (v, w) in c.iter_mut().zip(&pr) { *v -= f * w; } }); }
                    let y = panel::greedy_multi(&[&ops[o]], k, false, true, None, None); println!("{} spec dense {:?}\nfactor {:?}\nsame {}", ops[o].name, &x[..10], &y[..10], x == y); }
                return Ok(());
            }
            let out = &a[3]; std::fs::create_dir_all(out)?; let maxp: usize = a[4].parse()?;
            // BUDGETS: panel sizes evaluated (default 100,200,500,1000); PANELSET: panel methods kept (default all)
            let budgets: Vec<usize> = std::env::var("BUDGETS").unwrap_or("100,200,500,1000".into()).split(',').map(|x| x.parse().unwrap()).collect(); let kmax = budgets.iter().copied().max().unwrap().max(1000);
            let pset: Option<Vec<String>> = std::env::var("PANELSET").ok().map(|v| v.split(',').map(String::from).collect()); let idx: std::collections::HashMap<&str, usize> = rg.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
            let std5: Vec<usize> = std::fs::read_to_string(format!("{r}/standard_500.tsv"))?.lines().skip(1).filter_map(|l| idx.get(l.split('\t').nth(1).unwrap()).copied()).collect();
            let l1: Vec<usize> = std::fs::read_to_string(format!("{r}/l1000_landmarks.txt"))?.lines().filter_map(|s| idx.get(s.trim()).copied()).collect();
            let mut rnd: Vec<usize> = (0..rg.len()).collect(); let mut s = 5u64; eval::shuffle(&mut rnd, &mut s);
            // RESTRICT=1: every panel is chosen among the genes measured in the screen
            let restrict = std::env::var("RESTRICT").is_ok(); let alphas: Vec<f64> = std::env::var("ALPHAS").unwrap_or("1".into()).split(',').map(|x| x.parse().unwrap()).collect();
            for o in ops.iter_mut() { o.programs(); } eprintln!("programs {:.0}s", t0.elapsed().as_secs_f64());
            let mut cache: std::collections::HashMap<(Vec<usize>, Vec<bool>), Vec<(String, Vec<usize>)>> = Default::default();
            let mut fpn = std::fs::File::create(format!("{out}/panels.tsv"))?; use std::io::Write; writeln!(fpn, "atlases\tuniverse\tmethod\trank\tgene")?;
            let mut f = std::fs::File::create(format!("{out}/bench.tsv"))?; writeln!(f, "screen\tbudget\treference\talpha\tpanel\tn_measured\tn_eval\tn_resp\tspec_r\tratio\tde_recall\tde_opp\twin_vs_k562\tp_vs_k562")?;
            let mut fp = std::fs::File::create(format!("{out}/bench_perts.tsv"))?; writeln!(fp, "screen\treference\talpha\tpanel\tpert\tspec_r\tsecond_r")?;
            for sp in &a[5..] { let (n, p) = sp.split_once('=').unwrap(); let nl = n.to_lowercase();
                let t = eval::load(p, &format!("{p}.z.f32"))?; let tg: std::collections::HashSet<&str> = t.genes.iter().map(|x| x.as_str()).collect();
                let allowed: Vec<bool> = rg.iter().map(|x| !restrict || tg.contains(x.as_str())).collect();
                let train: Vec<usize> = (0..ops.len()).filter(|&i| !nl.contains(&ops[i].name)).collect(); let ck = (train.clone(), allowed.clone());
                if !cache.contains_key(&ck) {
                    let tr: Vec<&panel::Op> = train.iter().map(|&i| &ops[i]).collect(); let key: Vec<&str> = tr.iter().map(|o| o.name.as_str()).collect(); let key = key.join("+"); let al = Some(allowed.as_slice());
                    let ok = |v: &[usize]| -> Vec<usize> { v.iter().copied().filter(|&j| allowed[j]).take(kmax).collect() };
                    let mut hv: Vec<(f64, usize)> = (0..rg.len()).map(|j| (tr.iter().map(|o| o.s0[j] / o.s0.iter().sum::<f64>()).sum::<f64>(), j)).collect(); hv.sort_by(|x, y| y.0.total_cmp(&x.0)); let hv: Vec<usize> = hv.into_iter().map(|x| x.1).collect();
                    let k1 = [&ops[0]]; let cf: Vec<(&str, &[&panel::Op], bool, bool)> = vec![("multi", tr.as_slice(), false, false), ("multi_geo", tr.as_slice(), true, false), ("k562", &k1[..], false, false), ("multi_spec", tr.as_slice(), false, true), ("multi_geo_spec", tr.as_slice(), true, true), ("k562_spec", &k1[..], false, true)];
                    let mut ps: Vec<(String, Vec<usize>)> = cf.par_iter().filter(|c| pset.as_ref().map_or(true, |v| v.iter().any(|m| m == c.0))).map(|&(n, o, ge, sp)| (n.to_string(), panel::greedy_multi(o, kmax, ge, sp, al, None))).collect();
                    // COST=file (gene, share of the reads in control cells): panel by gain per read, a gene costing its share plus the share of an average measured gene
                    if let Ok(cf) = std::env::var("COST") { let sh: std::collections::HashMap<String, f64> = std::fs::read_to_string(cf)?.lines().skip(1).map(|l| { let x: Vec<&str> = l.split('\t').collect(); (x[0].to_string(), x[1].parse().unwrap()) }).collect(); let c0 = 1. / allowed.iter().filter(|x| **x).count() as f64;
                        let cost: Vec<f64> = rg.iter().map(|x| sh.get(x).copied().unwrap_or(0.) + c0).collect(); ps.push(("multi_cost".into(), panel::greedy_multi(tr.as_slice(), kmax, false, false, al, Some(&cost)))); } ps.extend(vec![ ("standard".into(), ok(&std5)), ("hvg".into(), ok(&hv)), ("l1000".into(), ok(&l1)), ("random".into(), ok(&rnd))]);
                    let un = allowed.iter().filter(|x| **x).count();
                    for (m, v) in &ps { for (i, &j) in v.iter().enumerate() { writeln!(fpn, "{key}\t{un}\t{m}\t{}\t{}", i + 1, rg[j])?; } }
                    eprintln!("panels {key} {un} {:.0}s", t0.elapsed().as_secs_f64()); cache.insert(ck.clone(), ps); }
                panel::bench(n, &t, &rg, &ops, &train, 0, &cache[&ck].iter().filter(|(m, _)| pset.as_ref().map_or(true, |v| v.contains(m))).cloned().collect::<Vec<_>>(), &budgets, &alphas, maxp, par, &mut f, &mut fp)?; eprintln!("{n} {:.0}s", t0.elapsed().as_secs_f64()); }
            Ok(())
        }
        _ => anyhow::bail!("ingest | eval"),
    }
}
