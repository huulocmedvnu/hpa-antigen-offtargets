# HPA antigen off-target catalogue

Human Protein Atlas (HPA) antibodies are raised against short recombinant protein fragments (PrESTs). This repository
tests whether raw HPA tissue staining in tissues that lack the target transcript follows the expression of other
human proteins sharing 8-residue stretches (8-mers) with the antigen, checks the prediction against the western blots
of the same antibodies, and provides a catalogue of predicted off-target proteins and the tissues where they are
expected to stain.

**Catalogue browser:** https://huulocmedvnu.github.io/hpa-antigen-offtargets/

**Archived release:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24704799.svg)](https://doi.org/10.5281/zenodo.24704799)

## Main results

All numbers are read from the tables in `results/`.

- Antigens of 6,118 of 21,757 HPA antibodies share at least one 8-mer with a protein of another gene.
- Confirmation set (target genes on even-numbered chromosomes, criterion fixed in advance): staining in tissues without
  target mRNA is more frequent where an off-target gene sharing at least two 8-mers is expressed (Mantel-Haenszel odds
  ratio 5.28, 95% CI 2.15 to 16.67, permutation P = 0.007). Paralogues sharing no 8-mer (1.17) and reversed-antigen
  decoys (1.31) show no association (`results/primary.tsv`).
- Western blots: off-target proteins of different mass predict additional bands (2.37) and single bands of the wrong
  size (4.71). Off-target proteins of similar mass do not (`results/layers.tsv`).
- Catalogue: 1,740 antibody and off-target pairs covering 953 antibodies (`results/catalogue.tsv`).

## Reproducing the analysis

Requirements: Linux or macOS, `curl`, `unzip`, `awk`, Rust (the toolchain in `rust-toolchain.toml` is installed by
rustup automatically), about 3 GB of free disk. Python 3 with plotly 5 and kaleido 0.2 is needed only for
the figures.

```
git clone https://github.com/huulocmedvnu/hpa-antigen-offtargets.git
cd hpa-antigen-offtargets
bash workflow/run.sh        # downloads the inputs, checks their SHA-256 and writes results/
bash workflow/verify.sh     # compares every table with results/SHA256SUMS
python3 figures/paper_figures.py
python3 scripts/build_site.py
```

`workflow/run.sh` downloads HPA version 26 (`v26.proteinatlas.org`) and Ensembl Compara release 116 and stops if a
checksum differs from `data/inputs.sha256`. The UniProt reviewed human proteome (release 2026_04, UP000005640) is
included in `data/` because the UniProt service returns only the current release. All random resampling uses a fixed
seed, so the tables are reproduced byte for byte. `THREADS` sets the number of worker threads (default 8).

`workflow/ycharos.sh` searches the YCharOS knockout characterisation reports on Zenodo for HPA antibodies. Its result
(`results/ycharos_hpa.tsv`, queried on 30 November 2026) depends on the reports available at query time and is not part
of the checksum test.

## Contents

- `src/`: the `hpaoff` command-line tool (Rust). Subcommands: `parse` (raw staining, antigens, western blot and
  immunofluorescence records from the HPA XML), `kmers` (shared antigen k-mers), `test` (primary test), `layers`
  (western blot, immunofluorescence, independent antibodies), `catalogue`, `figdata` (exploratory analyses and figure
  data).
- `workflow/`: the full pipeline and the reproduction check.
- `results/`: all result tables. `catalogue.tsv` is the catalogue. Column definitions are given in the header comments
  of `src/catalogue.rs` and in `ANALYSIS_PLAN.md`.
- `figures/`: figure script and figures.
- `docs/`: the catalogue browser (GitHub Pages), built by `scripts/build_site.py`.
- `ANALYSIS_PLAN.md`: definitions, statistics and the decision criterion fixed before the confirmation set was analysed.

## Catalogue columns

| column | meaning |
|---|---|
| antibody | HPA antibody identifier |
| target, target_name | Ensembl gene and symbol of the antibody target |
| validation | HPA reliability score of the antibody (tissue) |
| off_target, off_target_name | gene sharing 1 to 19 antigen 8-mers |
| shared_8mers | distinct antigen 8-mers found in the off-target protein |
| tissues_predicted | tissues with target nTPM below 0.5 and off-target nTPM of at least 10 |
| tissues_predicted_positive | those where the antibody stained at medium or high level |
| western_blot | HPA annotation of the first western blot |

Entries are predictions with concordant staining, not demonstrations of binding.

## Licence

Code: MIT (`LICENSE`). Result tables, the catalogue and the browser data are derived from Human Protein Atlas data and
are released under CC BY-SA 4.0 (`LICENSE-data`). The UniProt file in `data/` is distributed under CC BY 4.0 by the
UniProt Consortium.

## Citation

See `CITATION.cff`.
