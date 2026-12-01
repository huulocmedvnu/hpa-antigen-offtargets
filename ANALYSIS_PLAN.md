# Off-target staining of Human Protein Atlas antibodies predicted by shared antigen k-mers

Fixed before the confirmation split is analysed. A pilot (30 Nov 2026) used all antibodies together; the discovery
and confirmation splits below are new and the confirmation results have not been seen. Amendments are appended with
the reason and the date.

## Question

Human Protein Atlas (HPA) polyclonal antibodies are raised against short recombinant antigens (PrESTs). The atlas
curates gene-level protein expression with RNA data, so curated protein maps cannot be used to test RNA atlases
independently. In the raw per-antibody staining, does positivity in tissues that lack the target mRNA follow the
mRNA of other proteins that share 8-residue stretches with the antigen?

## Data (pinned)

- HPA v26: `proteinatlas.xml.gz` (raw IHC staining level per antibody, tissue and cell type; antigen sequence),
  `rna_tissue_consensus.tsv` (nTPM per gene and tissue), `proteinatlas.tsv` (UniProt accessions, chromosome).
- UniProt reviewed human proteome (UP000005640, release recorded at download).
- Ensembl Compara 116 human homologies (paralog types).

## Definitions

- Antibodies: HPA identifiers with an antigen of at least 30 residues. Tissue IHC names are matched to RNA tissues
  (lower case, replicate number removed); placenta is left out. A tissue is positive when any cell type has staining
  level high or medium.
- Tissues where the target mRNA is absent: target nTPM < 0.5.
- Shared k-mers: distinct 8-mers of the antigen found in any reviewed protein of another gene; low-complexity 8-mers
  (fewer than 4 distinct residues) are ignored; genes sharing at least 20 8-mers (read-through and fusion loci) are
  left out of the off-target sets.
- Sets per antibody: shared_ge1 (genes sharing at least one 8-mer), shared_ge2 (at least two), paralog_no_shared
  (Compara paralogs of the target that share no 8-mer), reversed_antigen (genes sharing an 8-mer with the reversed
  antigen; decoy).
- Exposure per tissue: the maximum nTPM over the set; high at least 10, low below 1, others ignored.

## Statistics

Mantel-Haenszel odds ratio of positivity (high vs low exposure) with antibodies as strata, over tissues where the
target mRNA is absent. 95% interval from 2,000 bootstrap resamples of antibodies. Permutation null: 1,000 shuffles
of the gene sets between antibodies of the same split. Ratio of odds ratios shared_ge2 / paralog_no_shared with an
interval from independent bootstraps.

Discovery split: target genes on odd-numbered chromosomes and X. Confirmation split: even-numbered chromosomes.

## Decision (confirmation split)

Supported when all hold:
1. OR(shared_ge2) exceeds the 97.5th percentile of its permutation null;
2. the lower bound of the ratio OR(shared_ge2) / OR(paralog_no_shared) is above 1;
3. the reversed-antigen decoy stays within its permutation null (negative control).

Positive control (must hold in both splits): positivity follows the target's own mRNA (nTPM >= 10 vs < 1) with
an OR above 2.

Fails when 1 or 2 does not hold in the confirmation split. A secondary layer (cell-line immunofluorescence location
of the antibody against the known location of the off-target protein) runs only if the primary test passes.

## Amendment 1 (30 Nov 2026, after the primary result, before any secondary layer was computed)

The primary test passed in the confirmation split. Two orthogonal layers from the same antibodies and the
sensitivity analyses are fixed here before they are run. Sets as above (shared_ge1, shared_ge2, paralog_no_shared,
reversed_antigen); exposure high at nTPM >= 10 and low below 1, others ignored; 2,000 antibody bootstraps; 1,000
permutations of the sets between antibodies.

Western blot (first HPA western blot per antibody; lanes matched to HPA cell-line or tissue RNA; plasma lanes ignored).
Exposure: maximum nTPM of the set genes over the blotted samples. Mantel-Haenszel strata: target mRNA in the blotted
samples (< 1, 1-10, >= 10).
- Extra band: "band of predicted size with additional bands" (1) against "single band of predicted size" (0).
- Wrong size: "single band differing more than 20% from the predicted size" (1) against "single band of predicted
  size" (0).
Each is computed with off-target genes whose protein mass (longest reviewed protein) differs from the target by more
than 20% (prediction: OR > 1) and, as an internal control, with off-target genes of similar mass (prediction: weaker,
because a band of similar size merges with the target band or is read as the predicted size).

Immunofluorescence (HPA cell-line ICC/IF, per antibody and cell line; antibody strata). Outcome: the reported
locations include a location of an off-target protein (gene-level HPA subcellular annotation). Primary: cytosol and
nucleoplasm are ignored as too common. Sensitivity: every location annotated for the target gene is ignored (this is
conservative, because the target's annotation is partly built from the same antibody).

The layers support the primary finding when shared_ge1 or shared_ge2 gives OR > 1 above the 97.5th percentile of the
permutation null in at least one of the two layers and the reversed-antigen decoy does not.

Sensitivity of the primary test: k = 7 and k = 9; testis left out; all reported as computed.

## Amendment 2 (30 Nov 2026, after the western blot and immunofluorescence layers, before this layer was computed)

Independent-antibody layer. HPA often stains one gene with two antibodies raised against different antigens. For
each ordered pair of HPA antibodies of the same gene whose antigens share no 8-mer, over tissues where the second
antibody is negative: outcome = the first antibody is positive; exposure = the first antibody's off-target set
(maximum nTPM, high >= 10, low < 1). Strata: antibody pairs. The second antibody controls for true target protein
in the tissue, so no RNA filter on the target is applied. Same sets, bootstrap (over pairs) and permutation null as
amendment 1. Support: shared_ge1 or shared_ge2 above the 97.5th percentile of the null, decoy not.
