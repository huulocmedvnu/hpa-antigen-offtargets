//! Antigen k-mers shared with other human proteins. A k-mer (k <= 8) is packed into a u64 (one byte per residue).
//! Output per antibody and other gene: the number of distinct antigen k-mers found in that gene's proteins.
use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

pub struct Antigen {
    pub ab: String,
    pub gene: String,
    pub seq: Vec<u8>,
}

/// HPA antibodies (ids starting with "HPA") with an antigen of at least 30 residues; first record per antibody.
pub fn load_antigens(path: &str) -> Result<Vec<Antigen>> {
    let mut seen = FxHashSet::default();
    let mut out = Vec::new();
    for line in BufReader::new(File::open(path)?).lines().skip(1) {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 3 || !f[1].starts_with("HPA") || f[2].len() < 30 || !seen.insert(f[1].to_string()) {
            continue;
        }
        out.push(Antigen { ab: f[1].into(), gene: f[0].into(), seq: f[2].as_bytes().to_vec() });
    }
    Ok(out)
}

/// UniProt accession -> Ensembl gene, from the HPA gene table (columns "Ensembl" and "Uniprot").
pub fn uniprot_map(path: &str) -> Result<FxHashMap<String, String>> {
    let mut lines = BufReader::new(File::open(path)?).lines();
    let head = lines.next().context("empty gene table")??;
    let h: Vec<&str> = head.split('\t').map(|s| s.trim_matches('"')).collect();
    let ie = h.iter().position(|&c| c == "Ensembl").context("Ensembl column")?;
    let iu = h.iter().position(|&c| c == "Uniprot").context("Uniprot column")?;
    let mut m = FxHashMap::default();
    for line in lines {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        for u in f.get(iu).unwrap_or(&"").trim_matches('"').split(',') {
            let u = u.trim();
            if !u.is_empty() {
                m.insert(u.to_string(), f[ie].to_string());
            }
        }
    }
    Ok(m)
}

pub fn read_fasta(path: &str) -> Result<Vec<(String, Vec<u8>)>> {
    let r: Box<dyn BufRead> = if path.ends_with(".gz") {
        Box::new(BufReader::new(MultiGzDecoder::new(File::open(path)?)))
    } else {
        Box::new(BufReader::new(File::open(path)?))
    };
    let mut out = Vec::new();
    for line in r.lines() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            let acc = h.split('|').nth(1).unwrap_or(h).to_string();
            out.push((acc, Vec::new()));
        } else if let Some(last) = out.last_mut() {
            last.1.extend_from_slice(line.trim().as_bytes());
        }
    }
    Ok(out)
}

fn pack(w: &[u8]) -> u64 {
    w.iter().fold(0u64, |h, &c| (h << 8) | c as u64)
}

/// Low-complexity k-mers (fewer than 4 distinct residues, e.g. EEEEEEEE, PSPSPSPS) match many unrelated proteins.
pub fn low_complexity(w: &[u8]) -> bool {
    let mut s = [false; 256];
    let mut n = 0;
    for &c in w {
        if !s[c as usize] {
            s[c as usize] = true;
            n += 1;
        }
    }
    n < 4 || w.iter().any(|&c| !c.is_ascii_uppercase() || c == b'X')
}

/// (antibody, other gene, number of shared distinct k-mers); the antibody's own target gene is left out.
pub fn shared(ags: &[Antigen], prots: &[(String, Vec<u8>)], u2e: &FxHashMap<String, String>, k: usize, reverse: bool) -> Vec<(u32, String, u32)> {
    let mut idx: FxHashMap<u64, Vec<u32>> = FxHashMap::default();
    for (i, a) in ags.iter().enumerate() {
        let s: Vec<u8> = if reverse { a.seq.iter().rev().copied().collect() } else { a.seq.clone() };
        let mut seen = FxHashSet::default();
        for w in s.windows(k) {
            if !low_complexity(w) && seen.insert(pack(w)) {
                idx.entry(pack(w)).or_default().push(i as u32);
            }
        }
    }
    // Per gene: the union of k-mers over its proteins (isoforms counted once).
    let mut by_gene: FxHashMap<&str, FxHashSet<u64>> = FxHashMap::default();
    for (acc, s) in prots {
        let Some(g) = u2e.get(acc) else { continue };
        let e = by_gene.entry(g.as_str()).or_default();
        for w in s.windows(k) {
            let p = pack(w);
            if idx.contains_key(&p) {
                e.insert(p);
            }
        }
    }
    let genes: Vec<(&str, FxHashSet<u64>)> = by_gene.into_iter().collect();
    let mut rows: Vec<(u32, String, u32)> = genes
        .par_iter()
        .flat_map_iter(|(g, ks)| {
            let mut c: FxHashMap<u32, u32> = FxHashMap::default();
            for p in ks {
                for &i in &idx[p] {
                    *c.entry(i).or_default() += 1;
                }
            }
            c.into_iter().filter(|&(i, _)| ags[i as usize].gene != *g).map(|(i, n)| (i, g.to_string(), n)).collect::<Vec<_>>()
        })
        .collect();
    rows.sort_unstable();
    rows
}

pub fn run(antigens: &str, proteome: &str, genes: &str, k: usize, out: &str) -> Result<()> {
    let ags = load_antigens(antigens)?;
    let prots = read_fasta(proteome)?;
    let u2e = uniprot_map(genes)?;
    let mut w = BufWriter::new(File::create(out)?);
    writeln!(w, "set\tantibody\toff_gene\tn_kmers")?;
    for (set, rev) in [("antigen", false), ("reversed", true)] {
        let rows = shared(&ags, &prots, &u2e, k, rev);
        let nab: FxHashSet<u32> = rows.iter().map(|r| r.0).collect();
        eprintln!("{set}: {} antibodies, {} with a shared {k}-mer, {} antibody-gene pairs", ags.len(), nab.len(), rows.len());
        for (i, g, n) in rows {
            writeln!(w, "{set}\t{}\t{g}\t{n}", ags[i as usize].ab)?;
        }
    }
    w.flush()?;
    Ok(())
}
