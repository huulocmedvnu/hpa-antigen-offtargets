#!/bin/bash
# Full analysis: downloads the pinned public inputs, checks their SHA-256, builds the tool and writes every table in
# results/. RUN (default ./run) holds inputs and intermediates. THREADS sets the number of worker threads.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
RUN=${RUN:-$REPO/run}
BIN=$REPO/target/release/hpaoff
export RAYON_NUM_THREADS=${THREADS:-8}
mkdir -p "$RUN" "$REPO/results"
sha() { if command -v sha256sum >/dev/null; then sha256sum "$@"; else shasum -a 256 "$@"; fi; }
cd "$RUN"
get() { [ -s "$2" ] || curl -fsSL --retry 5 -o "$2" "$1"; }
# Human Protein Atlas version 26 and Ensembl Compara release 116.
get https://v26.proteinatlas.org/download/proteinatlas.xml.gz proteinatlas.xml.gz
get https://v26.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip rna_tissue_consensus.tsv.zip
get https://v26.proteinatlas.org/download/proteinatlas.tsv.zip proteinatlas.tsv.zip
get https://v26.proteinatlas.org/download/tsv/rna_celline.tsv.zip rna_celline.tsv.zip
get https://v26.proteinatlas.org/download/tsv/subcellular_location.tsv.zip subcellular_location.tsv.zip
get https://v26.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip normal_ihc_data.tsv.zip
get https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/homo_sapiens/Compara.116.protein_default.homologies.tsv.gz compara116.tsv.gz
# UniProt reviewed human proteome, release 2026_04 (UP000005640), shipped in data/ because the UniProt REST
# service always returns the current release.
cp -n "$REPO/data/uniprot_human_reviewed_2026_04.fasta.gz" uniprot_human_reviewed.fasta.gz
for z in rna_tissue_consensus proteinatlas rna_celline subcellular_location normal_ihc_data; do
  [ -s $z.tsv ] || unzip -o -q $z.tsv.zip
done
sha -c "$REPO/data/inputs.sha256"
cd "$REPO"
cargo build --release --locked
[ -s "$RUN/wb.tsv" ] || "$BIN" parse --xml "$RUN/proteinatlas.xml.gz" --out-staining "$RUN/staining.tsv" --out-antigens "$RUN/antigens.tsv" \
  --out-wb "$RUN/wb.tsv" --out-if "$RUN/if.tsv"
for k in 7 8 9; do
  [ -s "$RUN/offtargets_k$k.tsv" ] || "$BIN" kmers --antigens "$RUN/antigens.tsv" --proteome "$RUN/uniprot_human_reviewed.fasta.gz" \
    --genes "$RUN/proteinatlas.tsv" --k $k --out "$RUN/offtargets_k$k.tsv" 2> results/kmers_k$k.log
done
T="--staining $RUN/staining.tsv --rna $RUN/rna_tissue_consensus.tsv --genes $RUN/proteinatlas.tsv --paralogs $RUN/compara116.tsv.gz"
"$BIN" test $T --offtargets "$RUN/offtargets_k8.tsv" --out results/primary.tsv 2> results/test.log
"$BIN" test $T --offtargets "$RUN/offtargets_k7.tsv" --out results/sens_k7.tsv 2>> results/test.log
"$BIN" test $T --offtargets "$RUN/offtargets_k9.tsv" --out results/sens_k9.tsv 2>> results/test.log
"$BIN" test $T --offtargets "$RUN/offtargets_k8.tsv" --exclude testis --out results/sens_no_testis.tsv 2>> results/test.log
"$BIN" layers --staining "$RUN/staining.tsv" --wb "$RUN/wb.tsv" --ifl "$RUN/if.tsv" --antigens "$RUN/antigens.tsv" --rna-tissue "$RUN/rna_tissue_consensus.tsv" \
  --rna-celline "$RUN/rna_celline.tsv" --subcellular "$RUN/subcellular_location.tsv" --offtargets "$RUN/offtargets_k8.tsv" \
  --paralogs "$RUN/compara116.tsv.gz" --proteome "$RUN/uniprot_human_reviewed.fasta.gz" --genes "$RUN/proteinatlas.tsv" \
  --out results/layers.tsv 2> results/layers.log
C="--staining $RUN/staining.tsv --antigens $RUN/antigens.tsv --rna $RUN/rna_tissue_consensus.tsv --curated $RUN/normal_ihc_data.tsv --wb $RUN/wb.tsv"
"$BIN" catalogue $C --offtargets "$RUN/offtargets_k8.tsv" --out results/catalogue.tsv --summary results/catalogue_summary.tsv
# Chance baseline: the same summary with the reversed-antigen sets.
awk -F"\t" -v OFS="\t" 'NR==1{print;next} $1=="reversed"{$1="antigen"; print}' "$RUN/offtargets_k8.tsv" > "$RUN/offtargets_k8_decoy.tsv"
"$BIN" catalogue $C --offtargets "$RUN/offtargets_k8_decoy.tsv" --out "$RUN/catalogue_decoy.tsv" --summary results/catalogue_summary_decoy.tsv
# Exploratory analyses (both sets pooled) and data for the example figure.
"$BIN" figdata --staining "$RUN/staining.tsv" --rna "$RUN/rna_tissue_consensus.tsv" --antigens "$RUN/antigens.tsv" \
  --offtargets "$RUN/offtargets_k8.tsv" --paralogs "$RUN/compara116.tsv.gz" --proteome "$RUN/uniprot_human_reviewed.fasta.gz" \
  --genes "$RUN/proteinatlas.tsv" --example HPA007261:ENSG00000171346 --example HPA019696:ENSG00000186081 \
  --example HPA000536:ENSG00000129194 --example HPA019518:ENSG00000137648 --out-prefix results/figdata
# Descriptive counts: antibodies and target genes with raw tissue staining, tissues matched to RNA (placenta excluded).
awk -F"\t" 'NR>1 && $2 ~ /^HPA/ {a[$2]; g[$1]} END {print length(a) "\t" length(g)}' "$RUN/staining.tsv" > "$RUN/desc_ab.txt"
awk -F"\t" 'NR>1 {print tolower($3)}' "$RUN/rna_tissue_consensus.tsv" | sort -u > "$RUN/rna_tissues.txt"
awk -F"\t" 'NR>1 && $2 ~ /^HPA/ {t=tolower($3); sub(/ [0-9]+$/, "", t); print t}' "$RUN/staining.tsv" | sort -u > "$RUN/ihc_tissues.txt"
nt=$(comm -12 "$RUN/rna_tissues.txt" "$RUN/ihc_tissues.txt" | grep -vc '^placenta$')
read -r na ng < "$RUN/desc_ab.txt"
printf 'measure\tvalue\nhpa_antibodies_with_tissue_staining\t%s\ntarget_genes_with_tissue_staining\t%s\nihc_tissues_matched_to_rna_excluding_placenta\t%s\n' \
  "$na" "$ng" "$nt" > results/descriptives.tsv
echo "analysis finished"
