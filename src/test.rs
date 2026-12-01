//! Within-antibody Mantel-Haenszel odds ratio of raw IHC positivity in tissues where the target mRNA is absent,
//! comparing tissues where a candidate off-target gene set is highly expressed (max nTPM >= 10) with tissues where it
//! is not expressed (max nTPM < 1). Bootstrap over antibodies, permutation null by shuffling the gene sets between
//! antibodies, discovery / confirmation split by the chromosome of the antibody's target gene.
use anyhow::{Context, Result};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

const HI: f64 = 10.0;
const LO: f64 = 1.0;
const ABSENT: f64 = 0.5;

pub struct Rna {
    pub tissues: FxHashMap<String, usize>,
    pub genes: FxHashMap<String, usize>,
    pub v: Vec<Vec<f64>>, // gene x tissue nTPM
}

/// Long table (Gene, <name column>, nTPM) -> gene x sample matrix; sample names lower case.
pub fn load_rna_cols(path: &str, sample_col: &str) -> Result<Rna> {
    let mut r = Rna { tissues: FxHashMap::default(), genes: FxHashMap::default(), v: Vec::new() };
    let mut lines = BufReader::new(File::open(path)?).lines();
    let h = lines.next().context("empty RNA table")??;
    let h: Vec<&str> = h.split('\t').collect();
    let (ig, it, iv) = (
        h.iter().position(|&c| c == "Gene").context("Gene")?,
        h.iter().position(|&c| c == sample_col).context(sample_col.to_string())?,
        h.iter().position(|&c| c == "nTPM").context("nTPM")?,
    );
    let mut rows = Vec::new();
    for line in lines {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        let t = f[it].to_lowercase();
        let nt = r.tissues.len();
        let ti = *r.tissues.entry(t).or_insert(nt);
        let ng = r.genes.len();
        let gi = *r.genes.entry(f[ig].to_string()).or_insert(ng);
        rows.push((gi, ti, f[iv].parse::<f64>().unwrap_or(0.0)));
    }
    r.v = vec![vec![0.0; r.tissues.len()]; r.genes.len()];
    for (g, t, x) in rows {
        r.v[g][t] = x;
    }
    Ok(r)
}

pub fn load_rna(path: &str) -> Result<Rna> {
    load_rna_cols(path, "Tissue")
}

/// Normal-tissue IHC name -> RNA consensus tissue: lower case, trailing replicate number removed ("Skin 1" -> "skin").
fn tissue_key(t: &str) -> String {
    let t = t.trim();
    let t = match t.rsplit_once(' ') {
        Some((a, b)) if b.chars().all(|c| c.is_ascii_digit()) => a,
        _ => t,
    };
    t.to_lowercase()
}

/// Per antibody: target gene and (tissue index, positive) over tissues where the target mRNA is absent.
pub struct Ab {
    pub target: usize,
    pub tis: Vec<(usize, bool)>,
    pub all: Vec<(usize, bool)>,
}

pub fn load_staining(path: &str, rna: &Rna, exclude: &[String]) -> Result<FxHashMap<String, Ab>> {
    let mut m: FxHashMap<String, (usize, FxHashMap<usize, bool>)> = FxHashMap::default();
    for line in BufReader::new(File::open(path)?).lines().skip(1) {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 5 || !f[1].starts_with("HPA") {
            continue;
        }
        let key = tissue_key(f[2]);
        if key == "placenta" || exclude.contains(&key) {
            continue;
        }
        let (Some(&g), Some(&t)) = (rna.genes.get(f[0]), rna.tissues.get(&key)) else { continue };
        let pos = f[4] == "high" || f[4] == "medium";
        let e = m.entry(f[1].to_string()).or_insert_with(|| (g, FxHashMap::default()));
        *e.1.entry(t).or_insert(false) |= pos;
    }
    Ok(m
        .into_iter()
        .map(|(ab, (g, ts))| {
            let mut all: Vec<(usize, bool)> = ts.into_iter().collect();
            all.sort_unstable();
            let tis = all.iter().copied().filter(|&(t, _)| rna.v[g][t] < ABSENT).collect();
            (ab, Ab { target: g, tis, all })
        })
        .collect())
}

/// Mantel-Haenszel numerator and denominator contribution of one antibody stratum, or None if uninformative.
fn stratum(ab: &Ab, set: &[usize], rna: &Rna) -> Option<(f64, f64)> {
    if set.is_empty() {
        return None;
    }
    let (mut a, mut b, mut c, mut d) = (0.0, 0.0, 0.0, 0.0);
    for &(t, pos) in &ab.tis {
        let m = set.iter().map(|&g| rna.v[g][t]).fold(0.0, f64::max);
        let hi = if m >= HI {
            true
        } else if m < LO {
            false
        } else {
            continue;
        };
        match (hi, pos) {
            (true, true) => a += 1.0,
            (true, false) => b += 1.0,
            (false, true) => c += 1.0,
            (false, false) => d += 1.0,
        }
    }
    let n = a + b + c + d;
    if a + b == 0.0 || c + d == 0.0 {
        return None;
    }
    Some((a * d / n, b * c / n))
}

/// Positive control: target mRNA (nTPM >= 10 vs < 1) and positivity over all tissues of the antibody.
fn stratum_target(ab: &Ab, rna: &Rna) -> Option<(f64, f64)> {
    let fake = Ab { target: ab.target, tis: ab.all.clone(), all: Vec::new() };
    stratum(&fake, &[ab.target], rna)
}

pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545F4914F6CDD1D)
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

pub fn or_of(c: &[(f64, f64)]) -> f64 {
    let (n, d) = c.iter().fold((0.0, 0.0), |s, x| (s.0 + x.0, s.1 + x.1));
    n / d
}

pub fn boot(c: &[(f64, f64)], reps: usize, rng: &mut Rng) -> Vec<f64> {
    (0..reps)
        .map(|_| {
            let (mut n, mut d) = (0.0, 0.0);
            for _ in 0..c.len() {
                let x = c[rng.below(c.len())];
                n += x.0;
                d += x.1;
            }
            (n / d).ln()
        })
        .collect()
}

pub fn pct(v: &mut [f64], p: f64) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let i = ((v.len() - 1) as f64 * p).round() as usize;
    v[i]
}

#[allow(clippy::too_many_arguments)]
pub fn run(staining: &str, rna_path: &str, genes_path: &str, offt: &str, paralogs: &str, reps: usize, perms: usize, exclude: &[String], out: &str) -> Result<()> {
    let rna = load_rna(rna_path)?;
    let abs = load_staining(staining, &rna, exclude)?;
    // Chromosome of each gene (HPA gene table).
    let mut chrom: FxHashMap<String, String> = FxHashMap::default();
    {
        let mut lines = BufReader::new(File::open(genes_path)?).lines();
        let h = lines.next().context("empty gene table")??;
        let h: Vec<String> = h.split('\t').map(|s| s.trim_matches('"').to_string()).collect();
        let ie = h.iter().position(|c| c == "Ensembl").context("Ensembl")?;
        let ic = h.iter().position(|c| c == "Chromosome").context("Chromosome")?;
        for line in lines {
            let line = line?;
            let f: Vec<&str> = line.split('\t').collect();
            chrom.insert(f[ie].to_string(), f.get(ic).unwrap_or(&"").trim_matches('"').to_string());
        }
    }
    let gname: Vec<String> = {
        let mut v = vec![String::new(); rna.genes.len()];
        for (g, &i) in &rna.genes {
            v[i] = g.clone();
        }
        v
    };
    // Off-target sets from shared k-mers (genes sharing >= 20 k-mers are read-through or fusion loci: excluded).
    let mut e1: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    let mut e2: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    let mut dec: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    let mut any: FxHashMap<String, FxHashSet<usize>> = FxHashMap::default();
    for line in BufReader::new(File::open(offt)?).lines().skip(1) {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        let n: u32 = f[3].parse()?;
        let Some(&g) = rna.genes.get(f[2]) else { continue };
        if f[0] == "antigen" {
            any.entry(f[1].into()).or_default().insert(g);
        }
        if n >= 20 {
            continue;
        }
        if f[0] == "antigen" {
            e1.entry(f[1].into()).or_default().push(g);
            if n >= 2 {
                e2.entry(f[1].into()).or_default().push(g);
            }
        } else {
            dec.entry(f[1].into()).or_default().push(g);
        }
    }
    // Paralogs (Ensembl Compara, human-human paralog types).
    let mut par: FxHashMap<usize, FxHashSet<usize>> = FxHashMap::default();
    {
        let r: Box<dyn BufRead> = Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(File::open(paralogs)?)));
        let mut lines = r.lines();
        let h = lines.next().context("empty compara table")??;
        let h: Vec<&str> = h.split('\t').collect();
        let col = |n: &str| h.iter().position(|&c| c == n).context(n.to_string());
        let (ig, it, ih, is) = (col("gene_stable_id")?, col("homology_type")?, col("homology_gene_stable_id")?, col("homology_species")?);
        for line in lines {
            let line = line?;
            let f: Vec<&str> = line.split('\t').collect();
            if f[is] != "homo_sapiens" || !f[it].contains("paralog") {
                continue;
            }
            if let (Some(&a), Some(&b)) = (rna.genes.get(f[ig]), rna.genes.get(f[ih])) {
                par.entry(a).or_default().insert(b);
                par.entry(b).or_default().insert(a);
            }
        }
    }
    let empty = Vec::new();
    let mut w = BufWriter::new(File::create(out)?);
    writeln!(w, "split\tset\tn_antibodies\tOR\tci_lo\tci_hi\tnull_median\tnull_hi\tp_perm")?;
    let mut summary = Vec::new();
    for split in ["discovery", "confirmation"] {
        let keep = |ab: &Ab| {
            let c = chrom.get(&gname[ab.target]).map(|s| s.as_str()).unwrap_or("");
            match c.parse::<u32>() {
                Ok(n) => (n % 2 == 1) == (split == "discovery"),
                Err(_) => c == "X" && split == "discovery",
            }
        };
        let mut names: Vec<&String> = abs.iter().filter(|(_, a)| keep(a)).map(|(n, _)| n).collect();
        names.sort();
        let sets: Vec<(&str, Vec<Vec<usize>>)> = vec![
            ("shared_ge1", names.iter().map(|n| e1.get(*n).unwrap_or(&empty).clone()).collect()),
            ("shared_ge2", names.iter().map(|n| e2.get(*n).unwrap_or(&empty).clone()).collect()),
            (
                "paralog_no_shared",
                names
                    .iter()
                    .map(|n| {
                        let none = FxHashSet::default();
                        let s = any.get(*n).unwrap_or(&none);
                        let mut v: Vec<usize> = par.get(&abs[*n].target).map(|p| p.iter().copied().filter(|g| !s.contains(g)).collect()).unwrap_or_default();
                        v.sort_unstable();
                        v
                    })
                    .collect(),
            ),
            ("reversed_antigen", names.iter().map(|n| dec.get(*n).unwrap_or(&empty).clone()).collect()),
        ];
        let mut rng = Rng(0x5EED);
        let mut logs: FxHashMap<&str, Vec<f64>> = FxHashMap::default();
        for (set, lists) in &sets {
            let contrib: Vec<(f64, f64)> = names.iter().zip(lists).filter_map(|(n, l)| stratum(&abs[*n], l, &rna)).collect();
            let or = or_of(&contrib);
            let mut b = boot(&contrib, reps, &mut rng);
            let (lo, hi) = (pct(&mut b, 0.025).exp(), pct(&mut b, 0.975).exp());
            logs.insert(set, b.clone());
            // Null: the same gene sets given to other antibodies of the split.
            let with: Vec<usize> = (0..names.len()).filter(|&i| !lists[i].is_empty()).collect();
            let mut null: Vec<f64> = (0..perms)
                .map(|_| {
                    let mut perm = with.clone();
                    for i in (1..perm.len()).rev() {
                        perm.swap(i, rng.below(i + 1));
                    }
                    let c: Vec<(f64, f64)> = with.iter().zip(&perm).filter_map(|(&i, &j)| stratum(&abs[names[i]], &lists[j], &rna)).collect();
                    or_of(&c)
                })
                .collect();
            let p = (null.iter().filter(|&&x| x >= or).count() + 1) as f64 / (perms + 1) as f64;
            let (nm, nh) = (pct(&mut null, 0.5), pct(&mut null, 0.975));
            writeln!(w, "{split}\t{set}\t{}\t{or:.3}\t{lo:.3}\t{hi:.3}\t{nm:.3}\t{nh:.3}\t{p:.4}", contrib.len())?;
            summary.push((split, *set, or, nh));
        }
        // Primary contrast: shared_ge2 against paralogs without a shared k-mer (independent bootstrap of the two).
        let (a, b) = (&logs["shared_ge2"], &logs["paralog_no_shared"]);
        let mut d: Vec<f64> = a.iter().zip(b).map(|(x, y)| x - y).collect();
        let (dlo, dmed, dhi) = (pct(&mut d, 0.025), pct(&mut d, 0.5), pct(&mut d, 0.975));
        writeln!(w, "{split}\tratio_ge2_vs_paralog\tNA\t{:.3}\t{:.3}\t{:.3}\tNA\tNA\tNA", dmed.exp(), dlo.exp(), dhi.exp())?;
        // Positive control: the target's own mRNA.
        let pc: Vec<(f64, f64)> = names.iter().filter_map(|n| stratum_target(&abs[*n], &rna)).collect();
        let mut pb = boot(&pc, reps, &mut rng);
        writeln!(w, "{split}\ttarget_mrna\t{}\t{:.3}\t{:.3}\t{:.3}\tNA\tNA\tNA", pc.len(), or_of(&pc), pct(&mut pb, 0.025).exp(), pct(&mut pb, 0.975).exp())?;
        eprintln!("{split}: {} antibodies", names.len());
    }
    w.flush()?;
    Ok(())
}
