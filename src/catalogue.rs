//! Per-antibody catalogue of predicted off-target proteins and the tissues where they are expected to stain, and the
//! share of curated gene-level protein calls that rest on such tissues.
use crate::test::{load_rna, load_staining};
use anyhow::{Context, Result};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

fn rows(path: &str) -> Result<(Vec<String>, Vec<Vec<String>>)> {
    let mut l = BufReader::new(File::open(path)?).lines();
    let h = l.next().context("empty")??.split('\t').map(|s| s.trim_matches('"').to_string()).collect();
    let r = l.map(|x| x.map(|x| x.split('\t').map(String::from).collect())).collect::<Result<Vec<_>, _>>()?;
    Ok((h, r))
}

pub fn run(staining: &str, antigens: &str, offt: &str, rna_path: &str, curated: &str, wb: &str, out: &str, summary: &str) -> Result<()> {
    let rna = load_rna(rna_path)?;
    let st = load_staining(staining, &rna, &[])?;
    let mut tname = vec![String::new(); rna.tissues.len()];
    for (t, &i) in &rna.tissues {
        tname[i] = t.clone();
    }
    let (_, ag) = rows(antigens)?;
    let rel: FxHashMap<String, String> = ag.iter().filter(|r| r.len() > 4).map(|r| (r[1].clone(), r[3].clone())).collect();
    let (_, wbr) = rows(wb)?;
    let mut wbd: FxHashMap<String, String> = FxHashMap::default();
    for r in &wbr {
        if r.len() > 3 {
            wbd.entry(r[1].clone()).or_insert_with(|| r[3].clone());
        }
    }
    // Off-target genes (1-19 shared 8-mers) per antibody.
    let (_, off) = rows(offt)?;
    let mut sets: FxHashMap<String, Vec<(String, u32)>> = FxHashMap::default();
    for r in &off {
        let n: u32 = r[3].parse()?;
        if r[0] == "antigen" && n < 20 {
            sets.entry(r[1].clone()).or_default().push((r[2].clone(), n));
        }
    }
    let mut gname: FxHashMap<String, String> = FxHashMap::default();
    let (ch, cur) = rows(curated)?;
    let (ig, in_, it, il) = (
        ch.iter().position(|c| c == "Gene").context("Gene")?,
        ch.iter().position(|c| c == "Gene name").context("Gene name")?,
        ch.iter().position(|c| c == "Tissue").context("Tissue")?,
        ch.iter().position(|c| c == "Level").context("Level")?,
    );
    for r in &cur {
        gname.insert(r[ig].clone(), r[in_].clone());
    }
    let name = |g: &str| gname.get(g).cloned().unwrap_or_else(|| g.to_string());
    // Catalogue.
    let mut w = BufWriter::new(File::create(out)?);
    writeln!(w, "antibody\ttarget\ttarget_name\tvalidation\toff_target\toff_target_name\tshared_8mers\ttissues_predicted\ttissues_predicted_positive\twestern_blot")?;
    // Gene x tissue pairs where a raw positive of one of the gene's antibodies is explained by an off-target.
    let mut flagged: FxHashSet<(String, String)> = FxHashSet::default();
    let mut abs: Vec<&String> = sets.keys().filter(|a| st.contains_key(*a)).collect();
    abs.sort();
    let (mut n_ab_pred, mut n_ab_obs) = (0, 0);
    for ab in abs {
        let a = &st[ab];
        let tg = rna.genes.iter().find(|(_, &i)| i == a.target).map(|(g, _)| g.clone()).unwrap_or_default();
        let mut any_pred = false;
        let mut any_obs = false;
        for (g, n) in &sets[ab] {
            let Some(&gi) = rna.genes.get(g) else { continue };
            // Tissues without target mRNA where the off-target is expressed (nTPM >= 10).
            let pred: Vec<(usize, bool)> = a.tis.iter().copied().filter(|&(t, _)| rna.v[gi][t] >= 10.0).collect();
            if pred.is_empty() {
                continue;
            }
            any_pred = true;
            let posl: Vec<&str> = pred.iter().filter(|p| p.1).map(|p| tname[p.0].as_str()).collect();
            if !posl.is_empty() {
                any_obs = true;
                for t in &posl {
                    flagged.insert((tg.clone(), t.to_string()));
                }
            }
            let predl: Vec<&str> = pred.iter().map(|p| tname[p.0].as_str()).collect();
            writeln!(
                w,
                "{ab}\t{tg}\t{}\t{}\t{g}\t{}\t{n}\t{}\t{}\t{}",
                name(&tg),
                rel.get(ab).map(|s| s.as_str()).unwrap_or(""),
                name(g),
                predl.join(";"),
                posl.join(";"),
                wbd.get(ab).map(|s| s.as_str()).unwrap_or("")
            )?;
        }
        n_ab_pred += any_pred as usize;
        n_ab_obs += any_obs as usize;
    }
    w.flush()?;
    // Curated gene-level calls (detected) in tissues where the target mRNA is absent, and how many of them coincide
    // with a raw positive explained by an off-target.
    let mut absent_detected = 0usize;
    let mut absent_flagged = 0usize;
    let mut seen = FxHashSet::default();
    for r in &cur {
        if r.len() <= il || r[il] == "Not detected" || r[il].is_empty() {
            continue;
        }
        let t = r[it].to_lowercase();
        let t = match t.rsplit_once(' ') {
            Some((a, b)) if b.chars().all(|c| c.is_ascii_digit()) => a.to_string(),
            _ => t,
        };
        if !seen.insert((r[ig].clone(), t.clone())) {
            continue;
        }
        let (Some(&gi), Some(&ti)) = (rna.genes.get(&r[ig]), rna.tissues.get(&t)) else { continue };
        if rna.v[gi][ti] < 0.5 {
            absent_detected += 1;
            if flagged.contains(&(r[ig].clone(), t)) {
                absent_flagged += 1;
            }
        }
    }
    let mut s = BufWriter::new(File::create(summary)?);
    writeln!(s, "measure\tvalue")?;
    writeln!(s, "antibodies_with_offtarget_expressed_where_target_absent\t{n_ab_pred}")?;
    writeln!(s, "antibodies_raw_positive_in_such_tissue\t{n_ab_obs}")?;
    writeln!(s, "gene_tissue_pairs_raw_positive_explained\t{}", flagged.len())?;
    writeln!(s, "curated_detected_calls_target_mrna_absent\t{absent_detected}")?;
    writeln!(s, "of_which_coincide_with_offtarget_explained_raw_positive\t{absent_flagged}")?;
    s.flush()?;
    Ok(())
}
