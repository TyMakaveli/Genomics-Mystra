# GBA1 Parkinson's disease locus: colocalisation with brain eQTLs

Single-locus methods demonstration using Mystra

## Question

Does the Parkinson's disease (PD) association at *GBA1* (lead variant `1-155236376-C-T`, `rs2230288`, `p.Glu365Lys`, `legacy name E326K`;
-log10 p about 9.5 in GWAS63064) share a causal variant with a *GBA1* eQTL in GTEx nucleus accumbens (eQTL26555, N = 284)
or cerebellar hemisphere (eQTL26549, N = 276)?

## Files

* `coloc_gba1_pd.R`: the analysis (R, `coloc` and `data.table` packages).
* The three Mystra Conditional Analysis downloads were not included in this as only the trial licence is used. the TSVs can be recreated using the methods described: `63064-conditioning-rounds-results.tsv`, `20017762800026555-conditioning-rounds-results.tsv`, `20017762800026549-conditioning-rounds-results.tsv`.
* `coloc_results.tsv`: the script's output.

## Run

Set the R working directory to this folder, then `source("coloc_gba1_pd.R")`. The script prints the shared-variant count (1,630 for both eQTLs
with a 1 Mb GWAS export) and writes `coloc_results.tsv`.

## Methods

Unconditioned rows only (SE, MAF); variants matched on exact chr-pos-ref-alt. `coloc.abf` with default hypothesis priors.

The PD GWAS is case-control (161,740 samples, 2,864 cases); the eQTLs are quantitative. Because the eQTL effect scale is
not standardised, the effect-size prior sd is varied (0.15, 0.3, 0.5, via sdY = sd/0.15).

## Results

Mystra multi-trait colocalisation (MystraColoc), all analyses set to drive clustering: no clusters found (a6c6de3f-6a60-40b6-aae1-b63dc7f110cd, 1 Mb region).

`coloc.abf` posteriors, 1,630 shared variants:

|eQTL|eQTL prior sd|H1 (PD only)|H3 (distinct variants)|H4 (shared variant)|
|-|-|-|-|-|
|Nucleus accumbens|0.15|0.497|0.446|0.056|
|Nucleus accumbens|0.30|0.062|0.930|0.008|
|Nucleus accumbens|0.50|0.027|0.969|0.003|
|Cerebellar hemisphere|0.15|0.771|0.120|0.108|
|Cerebellar hemisphere|0.30|0.721|0.121|0.157|
|Cerebellar hemisphere|0.50|0.588|0.252|0.160|

The nucleus accumbens eQTL peaks at `1-154829845-C-T` (-log10 p 7.4), about 400 kb from the PD lead, where the PD GWAS shows no association (-log10 p 0.27).

## Interpretation

No evidence in these datasets for a shared causal variant between the PD signal and brain *GBA1* expression. This is compatible with a protein-altering
(missense) mechanism at the lead variant but does not prove one and also does not exclude regulation in other tissues, cell types or conditions.

## Limitations

* One locus, one gene, two tissues, eQTL N about 276-284: low power; a null is not evidence of absence.
* Conditioned rows were not used for colocalisation.
* H3 vs H1 for nucleus accumbens depends on the effect-size prior; H4 is low in every setting.
* Ancestry is about 90-96% European.
* The lead variant is in LD with nearby variants (e.g. `1-155235587-C-T`, 1 kb away, -log10 p 9.39), so the association alone does not identify the causal variant.

## Records

Mystra release 279\_2026\_11\_25T11\_50\_23; datasets GWAS63064, eQTL26555 (20017762800026555), eQTL26549 (20017762800026549); exported 30 Nov 2026.

## Proposed follow-up

Allele-specific expression or CRISPR-edited hiPSC-derived dopaminergic neurons to test the lead variant's effect on *GBA1* mRNA, protein and GCase activity.

