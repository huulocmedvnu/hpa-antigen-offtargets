//! Streaming parse of proteinatlas.xml.gz: per antibody, the antigen sequence and the raw IHC staining level of every
//! normal tissue cell type (before gene-level curation).
use anyhow::Result;
use flate2::read::MultiGzDecoder;
use quick_xml::events::Event;
use quick_xml::Reader;
use std::fs::File;
use std::io::{BufReader, BufWriter, Write};

fn attr(e: &quick_xml::events::BytesStart, key: &[u8]) -> Option<String> {
    e.attributes().flatten().find(|a| a.key.as_ref() == key).map(|a| String::from_utf8_lossy(&a.value).into_owned())
}

pub fn run(xml: &str, out_tissue: &str, out_antigen: &str, out_wb: &str, out_if: &str) -> Result<()> {
    let mut rd = Reader::from_reader(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(File::open(xml)?)));
    rd.config_mut().trim_text(true);
    let mut wt = BufWriter::new(File::create(out_tissue)?);
    let mut wa = BufWriter::new(File::create(out_antigen)?);
    writeln!(wt, "gene\tantibody\ttissue\tcell_type\tstaining")?;
    writeln!(wa, "gene\tantibody\tantigen\tvalidation\trna_consistency\tclonality\ttarget_kda")?;
    let mut wwb = BufWriter::new(File::create(out_wb)?);
    let mut wif = BufWriter::new(File::create(out_if)?);
    writeln!(wwb, "gene\tantibody\tvalidation\tdescription\tlanes")?;
    writeln!(wif, "gene\tantibody\tcell_line\tlocations")?;
    let (mut in_wb, mut in_if, mut in_ifdata, mut in_weights) = (false, false, false, false);
    let (mut wb_val, mut wb_desc, mut lanes) = (String::new(), String::new(), Vec::<String>::new());
    let (mut cl, mut locs, mut kda) = (String::new(), Vec::<String>::new(), Vec::<String>::new());
    let mut buf = Vec::new();
    let (mut gene, mut ab, mut clon) = (String::new(), String::new(), String::new());
    let (mut seq, mut valid, mut rnac) = (String::new(), String::new(), String::new());
    let (mut tissue, mut cell, mut stain) = (String::new(), String::new(), String::new());
    let (mut in_ab, mut in_ihc, mut in_cell, mut in_patient) = (false, false, false, false);
    // Element whose text is wanted next.
    let mut want: u8 = 0; // 1 antigen, 2 validation, 3 rna consistency, 4 tissue, 5 cell type, 6 staining
    let mut depth_entry_ident = false;
    loop {
        match rd.read_event_into(&mut buf)? {
            Event::Start(e) => {
                let name = e.name();
                match name.as_ref() {
                    b"entry" => {
                        gene.clear();
                        depth_entry_ident = true;
                    }
                    b"identifier" if depth_entry_ident && !in_ab => {
                        if attr(&e, b"db").as_deref() == Some("Ensembl") {
                            gene = attr(&e, b"id").unwrap_or_default();
                            depth_entry_ident = false;
                        }
                    }
                    b"antibody" => {
                        if let Some(id) = attr(&e, b"id") {
                            in_ab = true;
                            ab = id;
                            clon = attr(&e, b"clonality").unwrap_or_default();
                            seq.clear();
                            valid.clear();
                            rnac.clear();
                            kda.clear();
                        }
                    }
                    b"antigenSequence" if in_ab => want = 1,
                    b"antibodyTargetWeights" if in_ab => in_weights = true,
                    b"westernBlot" if in_ab => {
                        in_wb = attr(&e, b"technology").as_deref() == Some("WB");
                        wb_val.clear();
                        wb_desc.clear();
                        lanes.clear();
                    }
                    b"verification" if in_wb && attr(&e, b"type").as_deref() == Some("validation") => {
                        wb_desc = attr(&e, b"description").unwrap_or_default();
                        want = 7;
                    }
                    b"cellExpression" if in_ab => in_if = attr(&e, b"technology").as_deref() == Some("ICC/IF"),
                    b"data" if in_if => {
                        in_ifdata = true;
                        cl.clear();
                        locs.clear();
                    }
                    b"cellLine" if in_ifdata => want = 8,
                    b"location" if in_ifdata => want = 9,
                    b"tissueExpression" if in_ab => {
                        in_ihc = attr(&e, b"assayType").as_deref() == Some("tissue") && attr(&e, b"technology").as_deref() == Some("IHC");
                    }
                    b"verification" if in_ihc && attr(&e, b"type").as_deref() == Some("validation") => want = 2,
                    b"validation" if in_ihc && attr(&e, b"type").as_deref() == Some("RNAConsistency") => want = 3,
                    b"patient" => in_patient = true,
                    b"tissue" if in_ihc && !in_patient => want = 4,
                    b"tissueCell" if in_ihc => {
                        in_cell = true;
                        cell.clear();
                        stain.clear();
                    }
                    b"cellType" if in_cell => want = 5,
                    b"level" if in_cell && attr(&e, b"type").as_deref() == Some("staining") => want = 6,
                    _ => {}
                }
            }
            Event::Empty(e) => match e.name().as_ref() {
                b"lane" if in_wb => lanes.push(attr(&e, b"laneContent").unwrap_or_default()),
                b"weight" if in_weights => kda.push(attr(&e, b"value").unwrap_or_default()),
                _ => {}
            },
            Event::Text(t) if want != 0 => {
                let s = t.unescape()?.into_owned();
                match want {
                    1 => seq = s,
                    2 => valid = s,
                    3 => rnac = s,
                    4 => tissue = s,
                    5 => cell = s,
                    6 => stain = s,
                    7 => wb_val = s,
                    8 => cl = s,
                    _ => locs.push(s),
                }
                want = 0;
            }
            Event::End(e) => match e.name().as_ref() {
                b"tissueCell" if in_cell => {
                    in_cell = false;
                    writeln!(wt, "{gene}\t{ab}\t{tissue}\t{cell}\t{stain}")?;
                }
                b"patient" => in_patient = false,
                b"antibodyTargetWeights" => in_weights = false,
                b"westernBlot" if in_wb => {
                    in_wb = false;
                    let l: Vec<&str> = lanes.iter().map(|s| s.as_str()).filter(|s| *s != "Marker").collect();
                    writeln!(wwb, "{gene}\t{ab}\t{wb_val}\t{wb_desc}\t{}", l.join(";"))?;
                }
                b"cellExpression" => in_if = false,
                b"data" if in_ifdata => {
                    in_ifdata = false;
                    if !cl.is_empty() {
                        writeln!(wif, "{gene}\t{ab}\t{cl}\t{}", locs.join(";"))?;
                    }
                }
                b"tissueExpression" => in_ihc = false,
                b"antibody" if in_ab => {
                    in_ab = false;
                    writeln!(wa, "{gene}\t{ab}\t{seq}\t{valid}\t{rnac}\t{clon}\t{}", kda.join(";"))?;
                }
                _ => {}
            },
            Event::Eof => break,
            _ => {}
        }
        buf.clear();
    }
    wt.flush()?;
    wa.flush()?;
    wwb.flush()?;
    wif.flush()?;
    Ok(())
}
