//! Orthogonal layers for the same antibodies.
//! Western blot (WB): does the off-target gene's mRNA in the blotted samples predict extra bands or a single band of
//! the wrong size, when the off-target protein differs in mass from the target by more than 20%?
//! Immunofluorescence (IF): within an antibody, are the off-target protein's known locations reported more often in
//! cell lines that express the off-target mRNA?
use crate::test::{boot, load_rna, load_rna_cols, load_staining, or_of, pct, Rna, Rng};
use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

pub struct Inputs {
    pub staining: String,
    pub wb: String,
    pub ifl: String,
    pub antigens: String,
    pub rna_tissue: String,
    pub rna_celline: String,
    pub subcellular: String,
    pub offtargets: String,
    pub paralogs: String,
    pub proteome: String,
    pub genes: String,
}

/// One observation: stratum, exposure high (true) or low (false), outcome.
type Obs = (usize, bool, bool);

fn mh(obs: &[Obs], nstrata: usize) -> Vec<(f64, f64)> {
    let mut t = vec![[0.0f64; 4]; nstrata];
    for &(s, hi, y) in obs {
        t[s][(hi as usize) * 2 + y as usize] += 1.0;
    }
    t.iter()
        .filter_map(|c| {
            let (d, c_, b, a) = (c[0], c[1], c[2], c[3]); // lo&no, lo&yes, hi&no, hi&yes
            let n = a + b + c_ + d;
            if a + b == 0.0 || c_ + d == 0.0 || n == 0.0 {
                None
            } else {
                Some((a * d / n, b * c_ / n))
            }
        })
        .collect()
}

fn residue_mass(c: u8) -> f64 {
    match c {
        b'A' => 71.0788, b'R' => 156.1875, b'N' => 114.1038, b'D' => 115.0886, b'C' => 103.1388,
        b'E' => 129.1155, b'Q' => 128.1307, b'G' => 57.0519, b'H' => 137.1411, b'I' => 113.1594,
        b'L' => 113.1594, b'K' => 128.1741, b'M' => 131.1926, b'F' => 147.1766, b'P' => 97.1167,
        b'S' => 87.0782, b'T' => 101.1051, b'W' => 186.2132, b'Y' => 163.1760, b'V' => 99.1326,
        _ => 110.0,
    }
}

/// Gene -> mass (kDa) of its longest reviewed protein.
fn masses(proteome: &str, genes: &str) -> Result<FxHashMap<String, f64>> {
    let u2e = crate::kmers::uniprot_map(genes)?;
    let mut m: FxHashMap<String, f64> = FxHashMap::default();
    let mut acc = String::new();
    let mut mass = 0.0;
    let flush = |acc: &str, mass: f64, m: &mut FxHashMap<String, f64>| {
        if let Some(g) = u2e.get(acc) {
            let e = m.entry(g.clone()).or_insert(0.0);
            *e = e.max(mass / 1000.0);
        }
    };
    for line in BufReader::new(MultiGzDecoder::new(File::open(proteome)?)).lines() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            if !acc.is_empty() {
                flush(&acc, mass + 18.015, &mut m);
            }
            acc = h.split('|').nth(1).unwrap_or(h).to_string();
            mass = 0.0;
        } else {
            mass += line.trim().bytes().map(residue_mass).sum::<f64>();
        }
    }
    flush(&acc, mass + 18.015, &mut m);
    Ok(m)
}

fn read_tsv(path: &str) -> Result<(Vec<String>, Vec<Vec<String>>)> {
    let mut lines = BufReader::new(File::open(path)?).lines();
    let h: Vec<String> = lines.next().context("empty table")??.split('\t').map(|s| s.trim_matches('"').to_string()).collect();
    let rows = lines.map(|l| l.map(|l| l.split('\t').map(|s| s.to_string()).collect())).collect::<Result<Vec<_>, _>>()?;
    Ok((h, rows))
}

struct Sets {
    /// antibody -> (target gene, sets by name)
    sets: FxHashMap<String, Vec<Vec<String>>>,
    target: FxHashMap<String, String>,
}

const SET_NAMES: [&str; 4] = ["shared_ge1", "shared_ge2", "paralog_no_shared", "reversed_antigen"];

fn load_sets(inp: &Inputs) -> Result<Sets> {
    let (_, ag) = read_tsv(&inp.antigens)?;
    let target: FxHashMap<String, String> = ag.iter().filter(|r| r.len() > 1).map(|r| (r[1].clone(), r[0].clone())).collect();
    let (_, off) = read_tsv(&inp.offtargets)?;
    let mut sets: FxHashMap<String, Vec<Vec<String>>> = FxHashMap::default();
    let mut any: FxHashMap<String, FxHashSet<String>> = FxHashMap::default();
    for r in &off {
        let n: u32 = r[3].parse()?;
        if r[0] == "antigen" {
            any.entry(r[1].clone()).or_default().insert(r[2].clone());
        }
        if n >= 20 {
            continue;
        }
        let e = sets.entry(r[1].clone()).or_insert_with(|| vec![Vec::new(); 4]);
        if r[0] == "antigen" {
            e[0].push(r[2].clone());
            if n >= 2 {
                e[1].push(r[2].clone());
            }
        } else {
            e[3].push(r[2].clone());
        }
    }
    let mut par: FxHashMap<String, FxHashSet<String>> = FxHashMap::default();
    let mut lines = BufReader::new(MultiGzDecoder::new(File::open(&inp.paralogs)?)).lines();
    let h: Vec<String> = lines.next().context("compara")??.split('\t').map(String::from).collect();
    let col = |n: &str| h.iter().position(|c| c == n).context(n.to_string());
    let (ig, it, ih, is) = (col("gene_stable_id")?, col("homology_type")?, col("homology_gene_stable_id")?, col("homology_species")?);
    for line in lines {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f[is] == "homo_sapiens" && f[it].contains("paralog") {
            par.entry(f[ig].into()).or_default().insert(f[ih].into());
            par.entry(f[ih].into()).or_default().insert(f[ig].into());
        }
    }
    for (ab, g) in &target {
        let none = FxHashSet::default();
        let sh = any.get(ab).unwrap_or(&none);
        let p: Vec<String> = par.get(g).map(|p| p.iter().filter(|x| !sh.contains(*x)).cloned().collect()).unwrap_or_default();
        if !p.is_empty() {
            sets.entry(ab.clone()).or_insert_with(|| vec![Vec::new(); 4])[2] = p;
        }
    }
    Ok(Sets { sets, target })
}

fn norm(s: &str) -> String {
    s.chars().filter(|c| c.is_ascii_alphanumeric()).collect::<String>().to_lowercase()
}

fn expr(rna: &Rna, g: &str, s: usize) -> Option<f64> {
    rna.genes.get(g).map(|&i| rna.v[i][s])
}

/// Runs one layer: `obs_for(antibody index, gene set)` gives the observations of that antibody under a set.
fn report<F: Fn(usize, &[String]) -> Vec<Obs>>(
    w: &mut impl Write, layer: &str, abs: &[String], sets: &Sets, nstrata: usize, strat_per_ab: bool, reps: usize, perms: usize, obs_for: F,
) -> Result<()> {
    let mut rng = Rng(0x5EED);
    let empty: Vec<Vec<String>> = vec![Vec::new(); 4];
    for (k, name) in SET_NAMES.iter().enumerate() {
        let lists: Vec<&Vec<String>> = abs.iter().map(|a| &sets.sets.get(a).unwrap_or(&empty)[k]).collect();
        let collect = |assign: &dyn Fn(usize) -> usize| -> Vec<Vec<Obs>> {
            (0..abs.len()).filter(|&i| !lists[i].is_empty()).map(|i| obs_for(i, lists[assign(i)])).collect()
        };
        let per_ab = collect(&|i| i);
        let contrib = |groups: &[Vec<Obs>]| -> Vec<(f64, f64)> {
            if strat_per_ab {
                groups.iter().flat_map(|g| mh(&g.iter().map(|o| (0, o.1, o.2)).collect::<Vec<_>>(), 1)).collect()
            } else {
                mh(&groups.concat(), nstrata)
            }
        };
        let c = contrib(&per_ab);
        let n_obs: usize = per_ab.iter().map(|g| g.len()).sum();
        let n_ab = per_ab.iter().filter(|g| !g.is_empty()).count();
        if c.is_empty() {
            writeln!(w, "{layer}\t{name}\t{n_ab}\t{n_obs}\tNA\tNA\tNA\tNA\tNA\tNA")?;
            continue;
        }
        let or = or_of(&c);
        // Bootstrap over antibodies.
        let groups: Vec<&Vec<Obs>> = per_ab.iter().filter(|g| !g.is_empty()).collect();
        let mut b: Vec<f64> = (0..reps)
            .map(|_| {
                let s: Vec<Vec<Obs>> = (0..groups.len()).map(|_| groups[rng.below(groups.len())].clone()).collect();
                or_of(&contrib(&s)).ln()
            })
            .filter(|x| x.is_finite())
            .collect();
        if b.len() < reps / 2 {
            writeln!(w, "{layer}\t{name}\t{n_ab}\t{n_obs}\t{or:.3}\tNA\tNA\tNA\tNA\tNA")?;
            continue;
        }
        let (lo, hi) = (pct(&mut b, 0.025).exp(), pct(&mut b, 0.975).exp());
        // Null: sets shuffled between antibodies that have one.
        let with: Vec<usize> = (0..abs.len()).filter(|&i| !lists[i].is_empty()).collect();
        let mut null: Vec<f64> = (0..perms)
            .map(|_| {
                let mut p = with.clone();
                for i in (1..p.len()).rev() {
                    p.swap(i, rng.below(i + 1));
                }
                let map: FxHashMap<usize, usize> = with.iter().copied().zip(p).collect();
                or_of(&contrib(&collect(&|i| map[&i])))
            })
            .filter(|x| x.is_finite())
            .collect();
        if null.is_empty() {
            writeln!(w, "{layer}\t{name}\t{n_ab}\t{n_obs}\t{or:.3}\t{lo:.3}\t{hi:.3}\tNA\tNA\tNA")?;
            continue;
        }
        let p = (null.iter().filter(|&&x| x >= or).count() + 1) as f64 / (null.len() + 1) as f64;
        let (nm, nh) = (pct(&mut null, 0.5), pct(&mut null, 0.975));
        writeln!(w, "{layer}\t{name}\t{n_ab}\t{n_obs}\t{or:.3}\t{lo:.3}\t{hi:.3}\t{nm:.3}\t{nh:.3}\t{p:.4}")?;
    }
    let _ = boot; // shared helper kept in scope for symmetry with test.rs
    Ok(())
}

pub fn run(inp: &Inputs, reps: usize, perms: usize, out: &str) -> Result<()> {
    let tis = load_rna(&inp.rna_tissue)?;
    let mut cel = load_rna_cols(&inp.rna_celline, "Cell line")?;
    // Cell line names differ in punctuation between assays ("U-251MG" / "U-251 MG"): match on letters and digits.
    cel.tissues = cel.tissues.into_iter().map(|(k, v)| (norm(&k), v)).collect();
    let sets = load_sets(inp)?;
    let mass = masses(&inp.proteome, &inp.genes)?;
    let mut w = BufWriter::new(File::create(out)?);
    writeln!(w, "layer\tset\tn_antibodies\tn_obs\tOR\tci_lo\tci_hi\tnull_median\tnull_hi\tp_perm")?;

    // ---- Western blot ----
    let (_, wb) = read_tsv(&inp.wb)?;
    // Per antibody (first WB record): outcome class and lane sample expression accessor.
    let mut wbab: Vec<String> = Vec::new();
    let mut wbrec: Vec<(String, Vec<(bool, usize)>)> = Vec::new(); // description, lanes (is_cell_line, index)
    let mut seen = FxHashSet::default();
    for r in &wb {
        if r.len() < 5 || !r[1].starts_with("HPA") || !seen.insert(r[1].clone()) {
            continue;
        }
        let lanes: Vec<(bool, usize)> = r[4]
            .split(';')
            .filter_map(|l| {
                let l = l.trim().to_lowercase();
                cel.tissues.get(&norm(&l)).map(|&i| (true, i)).or_else(|| tis.tissues.get(&l).map(|&i| (false, i)))
            })
            .collect();
        if lanes.is_empty() {
            continue;
        }
        wbab.push(r[1].clone());
        wbrec.push((r[3].clone(), lanes));
    }
    let lane_max = |g: &str, lanes: &[(bool, usize)]| -> Option<f64> {
        lanes.iter().filter_map(|&(c, i)| if c { expr(&cel, g, i) } else { expr(&tis, g, i) }).reduce(f64::max)
    };
    // Strata: target mRNA in the lanes (<1, 1-10, >=10).
    let strat = |ab: &str, lanes: &[(bool, usize)]| -> Option<usize> {
        let m = lane_max(&sets.target[ab], lanes)?;
        Some(if m < 1.0 { 0 } else if m < 10.0 { 1 } else { 2 })
    };
    for (layer, differ) in [("wb_extra_band", true), ("wb_extra_band_similar_mass", false), ("wb_wrong_size", true), ("wb_wrong_size_similar_mass", false)] {
        let extra = layer.starts_with("wb_extra");
        let obs_for = |i: usize, set: &[String]| -> Vec<Obs> {
            let ab = &wbab[i];
            let (desc, lanes) = &wbrec[i];
            let y = if extra {
                if desc.starts_with("Band of predicted size") {
                    desc.contains("additional bands")
                } else if desc.starts_with("Single band corresponding") {
                    false
                } else {
                    return Vec::new();
                }
            } else if desc.starts_with("Single band differing") {
                true
            } else if desc.starts_with("Single band corresponding") {
                false
            } else {
                return Vec::new();
            };
            let Some(s) = strat(ab, lanes) else { return Vec::new() };
            let Some(&mt) = mass.get(&sets.target[ab]) else { return Vec::new() };
            let genes: Vec<&String> = set
                .iter()
                .filter(|g| mass.get(*g).map(|&m| ((m - mt).abs() / mt > 0.2) == differ).unwrap_or(false))
                .collect();
            let m = genes.iter().filter_map(|g| lane_max(g, lanes)).fold(f64::NAN, f64::max);
            if m.is_nan() || (1.0..10.0).contains(&m) {
                return Vec::new();
            }
            vec![(s, m >= 10.0, y)]
        };
        report(&mut w, layer, &wbab, &sets, 3, false, reps, perms, obs_for)?;
    }

    // ---- Immunofluorescence ----
    let (sh, sub) = read_tsv(&inp.subcellular)?;
    let ig = sh.iter().position(|c| c == "Gene").context("Gene")?;
    let im = sh.iter().position(|c| c == "Main location").context("Main location")?;
    let ia = sh.iter().position(|c| c == "Additional location").context("Additional location")?;
    let mut loc: FxHashMap<String, FxHashSet<String>> = FxHashMap::default();
    for r in &sub {
        let e = loc.entry(r[ig].clone()).or_default();
        for x in [r.get(im), r.get(ia)].into_iter().flatten() {
            for l in x.split(';').map(|s| s.trim().to_lowercase()).filter(|s| !s.is_empty()) {
                e.insert(l);
            }
        }
    }
    let (_, ifr) = read_tsv(&inp.ifl)?;
    let mut ifab: Vec<String> = Vec::new();
    let mut ifrec: Vec<Vec<(usize, FxHashSet<String>)>> = Vec::new();
    let mut pos: FxHashMap<String, usize> = FxHashMap::default();
    for r in &ifr {
        if r.len() < 4 || !r[1].starts_with("HPA") {
            continue;
        }
        let Some(&ci) = cel.tissues.get(&norm(&r[2])) else { continue };
        let locs: FxHashSet<String> = r[3].split(';').map(|s| s.trim().to_lowercase()).filter(|s| !s.is_empty()).collect();
        let k = *pos.entry(r[1].clone()).or_insert_with(|| {
            ifab.push(r[1].clone());
            ifrec.push(Vec::new());
            ifab.len() - 1
        });
        ifrec[k].push((ci, locs));
    }
    // Locations of the off-target proteins; the two most common compartments are left out (primary), or every
    // location annotated for the target gene is left out (sensitivity).
    for (layer, not_target) in [("if_offtarget_location", false), ("if_offtarget_location_not_target", true)] {
        let obs_for = |i: usize, set: &[String]| -> Vec<Obs> {
            let ab = &ifab[i];
            let none = FxHashSet::default();
            let tl = loc.get(&sets.target[ab]).unwrap_or(&none);
            let spec: FxHashSet<&String> = set
                .iter()
                .filter_map(|g| loc.get(g))
                .flatten()
                .filter(|l| if not_target { !tl.contains(*l) } else { l.as_str() != "cytosol" && l.as_str() != "nucleoplasm" })
                .collect();
            if spec.is_empty() {
                return Vec::new();
            }
            ifrec[i]
                .iter()
                .filter_map(|(ci, locs)| {
                    let m = set.iter().filter_map(|g| expr(&cel, g, *ci)).fold(f64::NAN, f64::max);
                    if m.is_nan() || (1.0..10.0).contains(&m) {
                        return None;
                    }
                    Some((0, m >= 10.0, locs.iter().any(|l| spec.contains(l))))
                })
                .collect()
        };
        report(&mut w, layer, &ifab, &sets, 1, true, reps, perms, obs_for)?;
    }

    // ---- Independent antibodies of the same gene ----
    let st = load_staining(&inp.staining, &tis, &[])?;
    let (_, ag) = read_tsv(&inp.antigens)?;
    let mut by_gene: FxHashMap<String, Vec<(String, FxHashSet<Vec<u8>>)>> = FxHashMap::default();
    let mut seen_ab = FxHashSet::default();
    for r in &ag {
        if r.len() < 3 || !r[1].starts_with("HPA") || r[2].len() < 30 || !st.contains_key(&r[1]) || !seen_ab.insert(r[1].clone()) {
            continue;
        }
        let km: FxHashSet<Vec<u8>> = r[2].as_bytes().windows(8).map(|w| w.to_vec()).collect();
        by_gene.entry(r[0].clone()).or_default().push((r[1].clone(), km));
    }
    let mut pairs: Vec<(String, String)> = Vec::new();
    let mut genes: Vec<&String> = by_gene.keys().collect();
    genes.sort();
    for g in genes {
        let v = &by_gene[g];
        for (i, a) in v.iter().enumerate() {
            for (j, b) in v.iter().enumerate() {
                if i != j && a.1.is_disjoint(&b.1) {
                    pairs.push((a.0.clone(), b.0.clone()));
                }
            }
        }
    }
    let first: Vec<String> = pairs.iter().map(|p| p.0.clone()).collect();
    let obs_for = |i: usize, set: &[String]| -> Vec<Obs> {
        let (a, b) = (&st[&pairs[i].0], &st[&pairs[i].1]);
        let bneg: FxHashMap<usize, bool> = b.all.iter().copied().collect();
        a.all
            .iter()
            .filter_map(|&(t, pos)| {
                if bneg.get(&t) != Some(&false) {
                    return None;
                }
                let m = set.iter().filter_map(|g| expr(&tis, g, t)).fold(f64::NAN, f64::max);
                if m.is_nan() || (1.0..10.0).contains(&m) {
                    return None;
                }
                Some((0, m >= 10.0, pos))
            })
            .collect()
    };
    eprintln!("independent antibody pairs: {}", pairs.len());
    report(&mut w, "pair_discordance", &first, &sets, 1, true, reps, perms, obs_for)?;
    w.flush()?;
    Ok(())
}
