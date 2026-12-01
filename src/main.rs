use anyhow::Result;
use clap::{Parser, Subcommand};

mod catalogue;
mod figdata;
mod kmers;
mod layers;
mod parse;
mod test;

#[derive(Parser)]
#[command(version, about)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Raw per-antibody IHC staining and antigen sequences from proteinatlas.xml.gz.
    Parse {
        #[arg(long)]
        xml: String,
        #[arg(long)]
        out_staining: String,
        #[arg(long)]
        out_antigens: String,
        /// Western blot per antibody: validation, description, lanes.
        #[arg(long)]
        out_wb: String,
        /// Immunofluorescence per antibody and cell line: reported locations.
        #[arg(long)]
        out_if: String,
    },
    /// Antigen k-mers shared with other human proteins (and the reversed-antigen decoy).
    Kmers {
        #[arg(long)]
        antigens: String,
        #[arg(long)]
        proteome: String,
        /// HPA gene table (proteinatlas.tsv) for UniProt -> Ensembl.
        #[arg(long)]
        genes: String,
        #[arg(long, default_value_t = 8)]
        k: usize,
        #[arg(long)]
        out: String,
    },
    /// Odds ratios, bootstrap intervals and permutation nulls, discovery and confirmation splits.
    Test {
        #[arg(long)]
        staining: String,
        #[arg(long)]
        rna: String,
        #[arg(long)]
        genes: String,
        #[arg(long)]
        offtargets: String,
        #[arg(long)]
        paralogs: String,
        #[arg(long, default_value_t = 2000)]
        reps: usize,
        #[arg(long, default_value_t = 1000)]
        perms: usize,
        /// Tissues left out (lower case, comma-separated), for sensitivity analyses.
        #[arg(long, value_delimiter = ',')]
        exclude: Vec<String>,
        #[arg(long)]
        out: String,
    },
    /// Per-antibody catalogue of predicted off-targets and the curated calls they touch.
    Catalogue {
        #[arg(long)]
        staining: String,
        #[arg(long)]
        antigens: String,
        #[arg(long)]
        offtargets: String,
        #[arg(long)]
        rna: String,
        /// HPA normal_ihc_data.tsv (curated gene-level calls).
        #[arg(long)]
        curated: String,
        #[arg(long)]
        wb: String,
        #[arg(long)]
        out: String,
        #[arg(long)]
        summary: String,
    },
    /// Western blot and immunofluorescence layers.
    Layers {
        #[arg(long)]
        staining: String,
        #[arg(long)]
        wb: String,
        #[arg(long)]
        ifl: String,
        #[arg(long)]
        antigens: String,
        #[arg(long)]
        rna_tissue: String,
        #[arg(long)]
        rna_celline: String,
        #[arg(long)]
        subcellular: String,
        #[arg(long)]
        offtargets: String,
        #[arg(long)]
        paralogs: String,
        #[arg(long)]
        proteome: String,
        #[arg(long)]
        genes: String,
        #[arg(long, default_value_t = 2000)]
        reps: usize,
        #[arg(long, default_value_t = 1000)]
        perms: usize,
        #[arg(long)]
        out: String,
    },
    /// Exploratory figure data (splits pooled): exposure gradient, shared 8-mer dose, tissue burden, examples.
    Figdata {
        #[arg(long)]
        staining: String,
        #[arg(long)]
        rna: String,
        #[arg(long)]
        antigens: String,
        #[arg(long)]
        offtargets: String,
        #[arg(long)]
        paralogs: String,
        #[arg(long)]
        proteome: String,
        #[arg(long)]
        genes: String,
        /// ANTIBODY:ENSG of the off-target gene, repeatable.
        #[arg(long)]
        example: Vec<String>,
        #[arg(long, default_value_t = 2000)]
        reps: usize,
        #[arg(long)]
        out_prefix: String,
    },
}

fn main() -> Result<()> {
    match Cli::parse().cmd {
        Cmd::Parse { xml, out_staining, out_antigens, out_wb, out_if } => parse::run(&xml, &out_staining, &out_antigens, &out_wb, &out_if),
        Cmd::Kmers { antigens, proteome, genes, k, out } => kmers::run(&antigens, &proteome, &genes, k, &out),
        Cmd::Test { staining, rna, genes, offtargets, paralogs, reps, perms, exclude, out } => {
            test::run(&staining, &rna, &genes, &offtargets, &paralogs, reps, perms, &exclude, &out)
        }
        Cmd::Catalogue { staining, antigens, offtargets, rna, curated, wb, out, summary } => {
            catalogue::run(&staining, &antigens, &offtargets, &rna, &curated, &wb, &out, &summary)
        }
        Cmd::Layers { staining, wb, ifl, antigens, rna_tissue, rna_celline, subcellular, offtargets, paralogs, proteome, genes, reps, perms, out } => {
            layers::run(&layers::Inputs { staining, wb, ifl, antigens, rna_tissue, rna_celline, subcellular, offtargets, paralogs, proteome, genes }, reps, perms, &out)
        }
        Cmd::Figdata { staining, rna, antigens, offtargets, paralogs, proteome, genes, example, reps, out_prefix } => {
            figdata::run(&staining, &rna, &antigens, &offtargets, &paralogs, &proteome, &genes, &example, reps, &out_prefix)
        }
    }
}
