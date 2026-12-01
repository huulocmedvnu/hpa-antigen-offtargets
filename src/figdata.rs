//! Exploratory figure data, both splits pooled (the confirmatory tests are in `test`).
//! 1. Exposure gradient: Mantel-Haenszel odds ratio of positivity in tissues without target mRNA for off-target
//!    expression bins (1-10, 10-50, >= 50 nTPM) against < 1, per gene set, antibodies as strata.
//! 2. Shared 8-mer dose: odds ratio (>= 10 vs < 1 nTPM) for off-target genes binned by the number of shared 8-mers.
//! 3. Tissue burden: per tissue, antibody observations without target mRNA, positives, and positives where an
//!    off-target gene (1-19 shared 8-mers) or a decoy gene is expressed at >= 10 nTPM.
//! 4. Examples: per tissue target and off-target nTPM and the highest staining level of the antibody, and the
//!    positions of the shared 8-mers in the antigen and in the off-target protein.
use crate::kmers::{low_complexity, read_fasta, uniprot_map};
use crate::test::{boot, load_rna, load_staining, or_of, pct, Rna, Rng};
use anyhow::{Context, Result};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};


/// MH contribution of one antibody for exposure bin `hi` (lo <= x < hi_max) against x < 1.
fn stratum_bin(tis: &[(usize, bool)], set: &[usize], rna: &Rna, lo: f64, hi: f64) -> Option<(f64, f64)> {
    if set.is_empty() {
        return None;
    }
    let (mut a, mut b, mut c, mut d) = (0.0, 0.0, 0.0, 0.0);
    for &(t, pos) in tis {
        let m = set.iter().map(|&g| rna.v[g][t]).fold(0.0, f64::max);
        let e = if m >= lo && m < hi {
            true
        } else if m < 1.0 {
            false
        } else {
            continue;
        };
        match (e, pos) {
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

fn summarise(c: &[(f64, f64)], rng: &mut Rng, reps: usize) -> (usize, f64, f64, f64) {
    if c.is_empty() {
        return (0, f64::NAN, f64::NAN, f64::NAN);
    }
    let mut b = boot(c, reps, rng);
    b.retain(|x| x.is_finite());
    if b.is_empty() {
        return (c.len(), or_of(c), f64::NAN, f64::NAN);
    }
    (c.len(), or_of(c), pct(&mut b, 0.025).exp(), pct(&mut b, 0.975).exp())
}

#[allow(clippy::too_many_arguments)]
pub fn run(staining: &str, rna_path: &str, antigens: &str, offt: &str, paralogs: &str, proteome: &str, genes: &str,
           examples: &[String], reps: usize, out_prefix: &str) -> Result<()> {
    let rna = load_rna(rna_path)?;
    let abs = load_staining(staining, &rna, &[])?;
    let mut tname = vec![String::new(); rna.tissues.len()];
    for (t, &i) in &rna.tissues {
        tname[i] = t.clone();
    }
    // Off-target genes with their shared 8-mer counts, decoy genes, and every gene sharing any 8-mer.
    let mut off: FxHashMap<String, Vec<(usize, u32)>> = FxHashMap::default();
    let mut dec: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    let mut any: FxHashMap<String, FxHashSet<usize>> = FxHashMap::default();
    for line in BufReader::new(File::open(offt)?).lines().skip(1) {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        let n: u32 = f[3].parse()?;
        let Some(&g) = rna.genes.get(f[2]) else { continue };
        if f[0] == "antigen" {
            any.entry(f[1].into()).or_default().insert(g);
            if n < 20 {
                off.entry(f[1].into()).or_default().push((g, n));
            }
        } else if n < 20 {
            dec.entry(f[1].into()).or_default().push(g);
        }
    }
    let mut par: FxHashMap<usize, FxHashSet<usize>> = FxHashMap::default();
    {
        let r = BufReader::new(flate2::read::MultiGzDecoder::new(File::open(paralogs)?));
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
    let mut names: Vec<&String> = abs.keys().collect();
    names.sort();
    let empty_v = Vec::new();
    let empty_s = FxHashSet::default();
    let set_of = |kind: &str, n: &String, lo: u32, hi: u32| -> Vec<usize> {
        match kind {
            "shared" => off.get(n).unwrap_or(&empty_v).iter().filter(|(_, k)| *k >= lo && *k <= hi).map(|(g, _)| *g).collect(),
            "paralog_no_shared" => {
                let s = any.get(n).unwrap_or(&empty_s);
                par.get(&abs[n].target).map(|p| p.iter().copied().filter(|g| !s.contains(g)).collect()).unwrap_or_default()
            }
            _ => dec.get(n).cloned().unwrap_or_default(),
        }
    };
    let mut rng = Rng(0x5EED);

    // 1. Exposure gradient.
    let mut w = BufWriter::new(File::create(format!("{out_prefix}_gradient.tsv"))?);
    writeln!(w, "set\tbin\tn_antibodies\tOR\tci_lo\tci_hi")?;
    for (set, kind, lo, hi) in [("shared_ge2", "shared", 2, 19), ("paralog_no_shared", "paralog_no_shared", 0, 0), ("reversed_antigen", "decoy", 0, 0)] {
        let sets: Vec<Vec<usize>> = names.iter().map(|n| set_of(kind, n, lo, hi)).collect();
        for (bin, a, b) in [("1-10", 1.0, 10.0), ("10-50", 10.0, 50.0), (">=50", 50.0, f64::INFINITY)] {
            let c: Vec<(f64, f64)> = names.iter().zip(&sets).filter_map(|(n, s)| stratum_bin(&abs[*n].tis, s, &rna, a, b)).collect();
            let (k, or, l, h) = summarise(&c, &mut rng, reps);
            writeln!(w, "{set}\t{bin}\t{k}\t{or:.3}\t{l:.3}\t{h:.3}")?;
        }
    }
    w.flush()?;

    // 2. Shared 8-mer dose.
    let mut w = BufWriter::new(File::create(format!("{out_prefix}_kmer_dose.tsv"))?);
    writeln!(w, "shared_8mers\tn_antibodies\tOR\tci_lo\tci_hi")?;
    for (lab, lo, hi) in [("1", 1, 1), ("2", 2, 2), ("3-4", 3, 4), ("5-19", 5, 19)] {
        let c: Vec<(f64, f64)> = names
            .iter()
            .filter_map(|n| stratum_bin(&abs[*n].tis, &set_of("shared", n, lo, hi), &rna, 10.0, f64::INFINITY))
            .collect();
        let (k, or, l, h) = summarise(&c, &mut rng, reps);
        writeln!(w, "{lab}\t{k}\t{or:.3}\t{l:.3}\t{h:.3}")?;
    }
    w.flush()?;

    // Per antibody: 2 x 2 counts over tissues without target mRNA for each off-target gene sharing 2-19 8-mers
    // (gene expressed >= 10 nTPM against < 1), used to choose illustrative examples.
    let mut w = BufWriter::new(File::create(format!("{out_prefix}_per_antibody.tsv"))?);
    writeln!(w, "antibody\toff_target\tshared_8mers\tpos_expressed\tneg_expressed\tpos_not_expressed\tneg_not_expressed")?;
    for n in &names {
        for &(g, k) in off.get(*n).unwrap_or(&empty_v) {
            if k < 2 {
                continue;
            }
            let mut c = [0usize; 4];
            for &(t, pos) in &abs[*n].tis {
                let v = rna.v[g][t];
                let e = if v >= 10.0 { 0 } else if v < 1.0 { 2 } else { continue };
                c[e + if pos { 0 } else { 1 }] += 1;
            }
            writeln!(w, "{n}\t{}\t{k}\t{}\t{}\t{}\t{}", rna_gene_name(&rna, g), c[0], c[1], c[2], c[3])?;
        }
    }
    w.flush()?;

    // 3. Tissue burden.
    let nt = rna.tissues.len();
    let (mut obs, mut posn, mut expl, mut expl_dec) = (vec![0usize; nt], vec![0usize; nt], vec![0usize; nt], vec![0usize; nt]);
    for n in &names {
        let s = set_of("shared", n, 1, 19);
        let d = set_of("decoy", n, 0, 0);
        for &(t, pos) in &abs[*n].tis {
            obs[t] += 1;
            if pos {
                posn[t] += 1;
                if s.iter().any(|&g| rna.v[g][t] >= 10.0) {
                    expl[t] += 1;
                }
                if d.iter().any(|&g| rna.v[g][t] >= 10.0) {
                    expl_dec[t] += 1;
                }
            }
        }
    }
    let mut w = BufWriter::new(File::create(format!("{out_prefix}_tissues.tsv"))?);
    writeln!(w, "tissue\tobservations_target_absent\tpositive\tpositive_offtarget_expressed\tpositive_decoy_expressed")?;
    for t in 0..nt {
        if obs[t] > 0 {
            writeln!(w, "{}\t{}\t{}\t{}\t{}", tname[t], obs[t], posn[t], expl[t], expl_dec[t])?;
        }
    }
    w.flush()?;

    // 4. Examples: "ANTIBODY:OFFGENE" (Ensembl id of the off-target gene).
    let want: Vec<(String, String)> = examples.iter().filter_map(|e| e.split_once(':').map(|(a, b)| (a.to_string(), b.to_string()))).collect();
    let wanted_ab: FxHashSet<&str> = want.iter().map(|(a, _)| a.as_str()).collect();
    // Highest staining level per antibody and tissue (all cell types): 0 not detected, 1 low, 2 medium, 3 high.
    let mut lvl: FxHashMap<(String, usize), u8> = FxHashMap::default();
    for line in BufReader::new(File::open(staining)?).lines().skip(1) {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 5 || !wanted_ab.contains(f[1]) {
            continue;
        }
        let t = f[2].trim();
        let t = match t.rsplit_once(' ') {
            Some((a, b)) if b.chars().all(|c| c.is_ascii_digit()) => a,
            _ => t,
        }
        .to_lowercase();
        let Some(&ti) = rna.tissues.get(&t) else { continue };
        let v = match f[4] {
            "high" => 3,
            "medium" => 2,
            "low" => 1,
            _ => 0,
        };
        let e = lvl.entry((f[1].to_string(), ti)).or_insert(0);
        *e = (*e).max(v);
    }
    let mut antigen: FxHashMap<String, (String, String)> = FxHashMap::default();
    for line in BufReader::new(File::open(antigens)?).lines().skip(1) {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() > 2 && wanted_ab.contains(f[1]) && !antigen.contains_key(f[1]) {
            antigen.insert(f[1].to_string(), (f[0].to_string(), f[2].to_string()));
        }
    }
    let u2e = uniprot_map(genes)?;
    let fasta = read_fasta(proteome)?;
    let mut wt = BufWriter::new(File::create(format!("{out_prefix}_examples_tissues.tsv"))?);
    writeln!(wt, "antibody\toff_target\ttissue\ttarget_nTPM\toff_target_nTPM\tstaining")?;
    let mut ws = BufWriter::new(File::create(format!("{out_prefix}_examples_kmers.tsv"))?);
    writeln!(ws, "antibody\toff_target\tantigen\tuniprot\tprotein_length\tantigen_start\tprotein_start")?;
    for (ab, og) in &want {
        let (tg, seq) = antigen.get(ab).context(format!("no antigen for {ab}"))?;
        let (Some(&ti), Some(&oi)) = (rna.genes.get(tg), rna.genes.get(og)) else { continue };
        for t in 0..nt {
            if let Some(&l) = lvl.get(&(ab.clone(), t)) {
                writeln!(wt, "{ab}\t{og}\t{}\t{:.2}\t{:.2}\t{l}", tname[t], rna.v[ti][t], rna.v[oi][t])?;
            }
        }
        // Longest reviewed protein of the off-target gene and the shared 8-mer positions.
        let Some((acc, prot)) = fasta.iter().filter(|(a, _)| u2e.get(a) == Some(og)).max_by_key(|(_, p)| p.len()) else { continue };
        let s = seq.as_bytes();
        let mut pos_in_prot: FxHashMap<&[u8], usize> = FxHashMap::default();
        for (i, w8) in prot.windows(8).enumerate() {
            pos_in_prot.entry(w8).or_insert(i);
        }
        for (i, w8) in s.windows(8).enumerate() {
            if low_complexity(w8) {
                continue;
            }
            if let Some(&j) = pos_in_prot.get(w8) {
                writeln!(ws, "{ab}\t{og}\t{seq}\t{acc}\t{}\t{}\t{}", prot.len(), i + 1, j + 1)?;
            }
        }
    }
    wt.flush()?;
    ws.flush()?;
    Ok(())
}

fn rna_gene_name(rna: &Rna, g: usize) -> String {
    rna.genes.iter().find(|(_, &i)| i == g).map(|(k, _)| k.clone()).unwrap_or_default()
}
