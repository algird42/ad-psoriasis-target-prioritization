# Genetics-first target prioritisation for atopic dermatitis and psoriasis

An end-to-end, open-data pipeline that ranks candidate drug targets for atopic dermatitis (AD) and
psoriasis (PSO). It starts from GWAS fine-mapping and adds:

- colocalisation with eQTL and pQTL;
- cis-Mendelian randomisation;
- single-cell and spatial transcriptomics of lesional skin;
- direction-aware druggability.

The result is a transparent score with a sensitivity analysis. Everything runs on public
summary-level data on a 15 GB laptop.

## Contents

1. [Summary](#summary)
2. [Motivation and goals](#motivation-and-goals)
3. [What is new here](#what-is-new-here)
4. [Data](#data)
5. [Methods](#methods)
6. [Results](#results)
7. [Limitations](#limitations)
8. [Reproducibility](#reproducibility)
9. [Repository layout](#repository-layout)
10. [Acknowledgements and data licences](#acknowledgements-and-data-licences)
11. [Citation](#citation)

## Summary

| | AD | Psoriasis |
|---|---|---|
| FinnGen R13 SuSiE 95% credible sets (robust: lead p < 5e-8, not low purity) | 105 (76) | 67 (44) |
| Genes colocalising with an eQTL (coloc.bf_bf PP.H4 >= 0.8, skin / immune / blood) | 36 genes, 22 loci | 32 genes, 16 loci |
| Genes with a usable cis-pQTL instrument (cis-MR) | 11 of 75 candidates (both diseases) | |
| Genes ranked by the integrated score | 38 | 35 |

### Key findings

**IL18R1 is the best-supported AD target.** Three independent lines of evidence agree:

- eQTL colocalisation in immune cells (PP.H4 0.92);
- cis-MR from UKB-PPP plasma protein:
  - higher IL18R1 means higher AD risk, OR 1.24 per SD, p = 1e-35, 8 instruments;
  - the random-effects and weighted-median estimates agree;
- pQTL-GWAS colocalisation on FinnGen Olink and SomaScan: PP.H4 0.92 on all three probes, with the same lead variant.

In Visium sections it localises to the immune infiltrate. It is first or second under every weighting except
genetics-only. The only clinical-stage drug on the target (iboctadekin, recombinant IL-18) is an agonist.
That is the opposite of the direction the genetics supports, so it does not count as clinical validation.

**IL1RL1 (ST2) is the second protein-supported AD target.**

- cis-MR: OR 1.07 per SD (deCODE), concordant with UKB-PPP.
- pQTL colocalisation: PP.H4 0.72 on Olink (0.84 with p12 = 1e-5), 0.53 on SomaScan.

The anti-ST2 antibody astegolimab reached phase 3 in other indications but did not meet its primary endpoint
in a phase 2 AD trial (2022). The score keeps it as mechanism-level druggable and records the failure in a
`clinical_note` column. In skin it is a mast-cell gene: Xenium healthy skin shows it in mast cells, and it is
barely detected in Visium.

**IL2RA ranks first in the default score but is not trusted as causal.**

- The rank comes from druggability (basiliximab, an inhibitor) and from single-cell expression.
- The cis-MR rests on one SNP.
- pQTL colocalisation points to different causal variants (H3 dominates).
- It is 10th when only genetics is weighted.

**CCR7 is the most consistent spatial signal.** It is up in lesional skin in all three Visium datasets, in
both diseases, and lies in the T-cell / dendritic-cell infiltrate. It has eQTL colocalisation but no pQTL
evidence.

**The psoriasis ranking is flat (0.54-0.72).** No psoriasis candidate has protein-level evidence: no
significant robust MR, and no pQTL colocalisation. The order is therefore set by expression and spatial data
(PPIF, TUBG1, HSD17B1), not by causal protein evidence.

- IL23R has strong genetics (PP.H4 0.93) but is barely detected in spatial data.
- TNFAIP3 has a protective cis-MR (OR 0.56) from a protein-altering instrument and is loss-of-function
  intolerant (LOEUF < 0.35).

**Three genes are shared between the diseases.**

- PRR5L and PUS10 have high-confidence colocalisation in both diseases, but weak tractability.
- IL13 is shared only through a tier3 context (testis eQTL), even though it is the validated AD drug target.
  It is the reminder that eQTL colocalisation misses known biology (see Limitations).

![Priority heatmap](results/figures/priority_heatmap.png)

## Motivation and goals

Drug targets with human genetic support are about twice as likely to succeed in clinical development. For
inflammatory skin disease the gap between GWAS loci and actionable targets is large:

- most loci are non-coding;
- the relevant cell types (keratinocytes, skin-resident T cells, mast cells) are poorly covered by eQTL resources;
- AD and psoriasis share some loci but have opposite immune polarisation (type 2 vs type 17).

The project set out to:

1. map AD and psoriasis GWAS signals to effector genes with formal colocalisation, separating skin and
   immune contexts from unrelated tissues;
2. test whether the circulating protein is causal (cis-MR) and whether the protein QTL and the disease
   signal share a causal variant;
3. check that the candidates are expressed, and change, in lesional skin: single cell, spatial, and
   cell-type deconvolution;
4. add druggability that respects the direction of effect, and combine everything into one transparent
   score whose sensitivity to the weights is reported;
5. do all of it with public data, on modest hardware, so that anyone can reproduce it.

## What is new here

The individual methods are established. What this project adds is the combination and a set of design
choices that are often skipped.

- **Colocalisation without LD matrices.** FinnGen publishes SuSiE log Bayes factors per credible set, and
  eQTL Catalogue publishes the same for its SuSiE runs. `coloc.bf_bf` on these gives signal-level
  colocalisation, which handles multiple causal variants per locus and needs no in-sample LD. A first pass
  with CLPP (PIP products) was replaced, and the differences are documented (`clpp_vs_lbf.tsv`).
- **Tissue tiers.** Colocalisations are tiered:
  - tier1: skin and immune cell types;
  - tier2: blood, LCL, spleen;
  - tier3: everything else, for example testis.

  Only tier1 and tier2 drive the ranking. A "ubiquitous eQTL" flag halves the genetic score of genes that
  colocalise in most GTEx tissues where they have an eQTL.
- **pQTL colocalisation on open pQTL data.** UKB-PPP and deCODE full summary statistics need registration.
  The public FinnGen proteomics release (Olink n = 619, SomaScan n = 828; same variant IDs as the FinnGen
  GWAS) gives a registration-free check of whether the MR instrument and the disease signal share a variant.
- **Direction-aware druggability.**
  - A clinical drug counts for a gene only if the protein is a direct and specific target of the drug's
    mechanism (at most 5 genes in the mechanism) and the drug is not withdrawn.
  - Its action must match the direction implied by genetics. For example, the IL-18 agonist iboctadekin
    does not validate IL18R1 for a disease where more receptor means more risk.
  - Known trial failures stay visible in `clinical_note` instead of silently inflating or deflating the score.
- **AD and psoriasis analysed side by side** with identical methods, so shared and disease-specific targets
  are directly comparable.
- **Spatial validation at three levels:**
  - zone localisation by marker-signature correlation;
  - lesional vs non-lesional pseudobulk with replication across four Visium datasets and CosMx 6K;
  - reference-based deconvolution against a skin single-cell atlas (RCTD, with an NNLS sensitivity
    analysis).
- **Everything under a 6 GB memory cap.** HDF5 and Parquet files of 2-12 GB are streamed in chunks, and
  every heavy step runs in a memory-limited scope.

## Data

All inputs are public, summary-level or processed data. Sizes are the downloaded files.
`data/manifest.txt` lists every URL with its size, and `make data` downloads it.

| Layer | Source | Accession / link | Disease / tissue | n | Format, size | Access |
|---|---|---|---|---|---|---|
| GWAS + fine-mapping | FinnGen R13 | [finngen.fi](https://www.finngen.fi/en/access_results), endpoints `L12_ATOPIC`, `L12_PSORIASIS` | AD, psoriasis (Finnish biobank) | see FinnGen R13 endpoint pages | summary stats 0.8 GB each; SuSiE snp/cred 0.3-0.5 GB | public, attribution |
| eQTL fine-mapping (lbf) | eQTL Catalogue r8 | [ebi.ac.uk/eqtl](https://www.ebi.ac.uk/eqtl/), 22 datasets | GTEx v10 skin x2, blood, LCL, testis; OneK1K (15 immune cell types); INTERVAL blood RNA; MAGE LCL | 89-4,729 per dataset | `*.lbf_variable.parquet`, 0.1-8 GB each | CC BY 4.0 |
| eQTL credible sets | eQTL Catalogue r8-beta (Zenodo 22846842); GTEx v10 SuSiE | [zenodo.org/records/22846842](https://zenodo.org/records/22846842) | all tissues (tier3 screen, ubiquity flag) | | parquet 0.78 GB; tar 0.17 GB | CC BY 4.0; GTEx open access |
| cis-pQTL instruments | UKB-PPP, Sun et al. 2023 *Nature*, Suppl. Tables 14 and 16 | [doi:10.1038/s41586-023-06592-6](https://doi.org/10.1038/s41586-023-06592-6) | plasma, Olink | ~34.5k (EUR discovery) | xlsx 34 MB | open-access article |
| cis-pQTL instruments | deCODE, Ferkingstad et al. 2021 *Nat Genet*, Suppl. Tables 2 and 8 | [doi:10.1038/s41588-021-00978-w](https://doi.org/10.1038/s41588-021-00978-w) | plasma, SomaScan | ~35.6k | xlsx 44 MB | article supplement |
| pQTL fine-mapping + cis windows | FinnGen proteomics, release 2023_03_02 | `gs://finngen-public-data-r10/omics/proteomics/` | plasma, Olink Explore 3072 / SomaScan v4.1 | 619 / 828 | SuSiE files + tabix windows, 106 MB for 48 probes | public, attribution |
| scRNA-seq | Reynolds et al. 2021 *Science* | [Zenodo 4569496](https://zenodo.org/records/4569496) | healthy, AD, psoriasis skin | 451,594 cells | h5ad 3.9 GB | public |
| scRNA-seq | Broad AD skin atlas (CELLxGENE) | collection `5e143645-177c-45b6-952d-48770e29a54b` | AD lesional / non-lesional, healthy | see CELLxGENE | h5ad 2.5 GB | CC BY 4.0 |
| Visium | Schäbitz et al. 2022 | [GSE206391](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206391) | AD, psoriasis, lichen planus; L / NL | 59,319 spots; paired patients: AD 4, PSO 3, LP 5 | processed h5 1.7 GB | GEO, public |
| Visium (replication) | Mitamura et al. 2023 | [GSE197023](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197023) | AD L / NL, healthy | 6 paired donors | RAW tar 0.25 GB | GEO, public |
| Visium (replication) | Castillo et al. 2023 | [GSE202011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202011) | psoriasis L / NL, healthy | 9 paired patients | RAW tar 44 MB | GEO, public |
| Visium (replication) | Ma et al. 2023 | [GSE225475](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225475) | psoriasis lesional vs normal | 4 vs 2 | RAW tar 0.12 GB | GEO, public |
| CosMx 6K | GSE314158 | [GSE314158](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE314158) | psoriasis L / NL TMA | 7 pairs, 116 skin FOVs | expression + metadata 70 MB | GEO, public |
| Xenium | 10x Genomics demo data | [10x datasets](https://www.10xgenomics.com/datasets), hSkin non-diseased FFPE, sections 1-2 | healthy skin | 2 sections | outs.zip 11.8 + 7.6 GB (only 4 files used) | 10x terms of use |
| Druggability | Open Targets Platform (GraphQL API) | [platform.opentargets.org](https://platform.opentargets.org) | tractability, drugs, mechanisms, safety | | API | CC0 |
| Constraint | gnomAD v4 (GraphQL API) | [gnomad.broadinstitute.org](https://gnomad.broadinstitute.org) | LOEUF, pLI | | API | open, see gnomAD terms |

### Considered but not used

| Resource | Reason |
|---|---|
| UKB-PPP full summary statistics (Synapse) | Registration with two-factor authentication. The published conditional instruments are used instead. |
| deCODE full pQTL summary statistics | Download form plus emailed token, and the terms forbid redistributing the files. An optional branch exists (`08_coloc_pqtl_decode.R`) but was not run. |
| dbGaP / EGA skin eQTL, individual-level genotypes | Controlled access, so they do not fit an open, reproducible portfolio project. |
| Keratinocyte or skin-cell-type eQTL | No public fine-mapped resource in eQTL Catalogue at the time of analysis. |
| FASTQ / SRA for spatial data | Not needed: processed count matrices are used throughout. |

## Methods

Thresholds are given where they are used; the script docstrings repeat them.

### 01-02. Loci and first-pass colocalisation (`01_loci.py`, `02_coloc_clpp.py`)

- **Loci.** Each FinnGen R13 SuSiE 95% credible set (CS) is a locus.
  - The lead variant is the one with the highest CS-specific PIP.
  - A locus is robust if the lead p < 5e-8 and FinnGen does not flag the CS as low purity.
  - Genes within ±500 kb of the lead are taken from Ensembl REST (GRCh38).
- **CLPP screen.** For each GWAS CS × eQTL CS pair, CLPP = Σ PIP_gwas × PIP_eqtl over shared variants.
  - Variants are matched on hg38 chr:pos:ref:alt, with allele swaps allowed.
  - The eQTL credible sets come from GTEx v10 and eQTL Catalogue r8.
- **Why CLPP was replaced.** CLPP depends on PIP calibration in both studies and is diluted when a shared
  signal spreads over many variants in LD. It is kept only as a first pass and as the source of the tier3
  screen and the ubiquity flag.

### 03-04. coloc.bf_bf on SuSiE log Bayes factors (`03a`, `03b`, `03c`, `04`)

- **Inputs.**
  - GWAS: FinnGen per-CS log Bayes factors (`lbf_variable{L}`).
  - eQTL: eQTL Catalogue r8 `lbf_variable.parquet` for 22 datasets. Only eQTL components that form a
    credible set are tested.
- **Test.** coloc 5.2.3 `coloc.bf_bf` on every GWAS CS × eQTL CS pair in the window.
  - Priors: p1 = p2 = 1e-4, p12 = 5e-6; sensitivity p12 = 1e-5.
  - Colocalised if PP.H4 >= 0.8; sensitivity 0.5.
- **Tiers.**
  - tier1: GTEx skin (sun-exposed and not), 15 OneK1K immune cell types.
  - tier2: GTEx blood, GTEx LCL, MAGE LCL, INTERVAL blood RNA.
  - tier3: GTEx testis and the CLPP screen over all other tissues. Reported but not ranked; halved when used.
- **`ubiquitous_eqtl`.** CLPP-colocalised in >= 50% of the GTEx tissues where the gene has an eQTL CS, with
  at least 5 tissues.
- **Memory.** Parquet files of up to 8 GB are read row-group by row-group. `iter_batches` in pyarrow leaks
  memory on these files, so it is not used.
- **Outputs.** `coloc_lbf.tsv`, `candidate_genes_v2.tsv` (per gene × disease: max PP.H4, best context, tier
  counts, tier1 specificity), `clpp_vs_lbf.tsv`.

### 05. Single-cell expression (`05_scrna_expression.py`)

- **Reading.** Reynolds 2021 and the Broad AD atlas are read from raw counts with h5py, in 20,000-cell
  chunks, keeping only candidate genes. Expression is normalised to log1p(CP10k).
- **Per cell type** (coarse labels): fraction of expressing cells and mean expression. A gene is
  "expressed in skin" if >= 5% of cells express it in at least one cell type.
- **Lesional vs control.** Pseudobulk per sample × cell type (log2 CPM), Welch t-test. "Up in lesional"
  means log2FC >= 0.5 and nominal p < 0.05. This is a screen: p values are not corrected.

### 06. cis-Mendelian randomisation (`06_cis_mr.py`)

- **Exposures.**
  - UKB-PPP: conditionally independent cis-pQTL (ST16). Positions are lifted from hg19 to hg38 with
    pyliftover; the protein-altering variant (PAV) flag comes from ST14.
  - deCODE: cis sentinel and secondary pQTL (ST02). SE is derived from beta and −log10 P; the PAV flag
    comes from ST08.
  - Instruments: cis window ±1 Mb, p < 5e-8, F > 10.
- **Outcome.** FinnGen R13 AD and psoriasis, read by tabix.
  - Alleles are harmonised on hg38; a swap flips the sign.
  - Palindromic SNPs with MAF > 0.42 are dropped.
- **Estimators.**
  - Wald ratio for one SNP.
  - IVW fixed effects for two or more, with multiplicative random-effects p as a sensitivity check.
  - MR-Egger and weighted median for three or more SNPs.
  - Steiger directionality test.
  - Benjamini-Hochberg FDR per disease.
- **Flags.** Imprecise if OR_hi / OR_lo > 10; heterogeneity if Q p < 0.05; PAV instrument (possible
  epitope effect).
- **Sample overlap.** None: UK, Iceland and Finland.

### 07. Druggability (`07_druggability.py`)

- **Sources.**
  - Open Targets: tractability, `drugAndClinicalCandidates`, the mechanism of action of each drug
    (action type and target list), safety liabilities, and target-disease associations.
  - gnomAD v4: LOEUF and pLI.
  - Responses are cached in `results/api_cache/`.
- **Direct target rule.** A clinical-stage drug counts for a gene only if:
  - the gene is a target of the drug's mechanism, and that mechanism has at most 5 targets;
  - the drug is not withdrawn.

  This removes, for example, metformin and ME-344 (complex I, 50 genes) from NDUFAF1, multi-kinase
  inhibitors (11 genes) from PRKCQ, and withdrawn drugs (daclizumab, roflumilast, crisaborole).
  Pan-PDE4 inhibitors (4 genes) are kept for PDE4A.
- **Structural tractability.** Used when there is no counted drug. It relies only on structural and
  localisation evidence:
  - small molecule: structure with ligand, high-quality ligand or pocket;
  - antibody: high-confidence UniProt/GO location, signal peptide or transmembrane domain.

  Clinical-stage tractability labels are ignored because they can come from off-target drugs.
- **Drug-level table.** `druggability_drugs.tsv` lists every drug-target pair with stage, action type,
  number of mechanism targets, and whether it was counted.

### 08. pQTL × GWAS colocalisation (`08_coloc_pqtl.R`, `download/finngen_pqtl.sh`)

- **Data.** FinnGen proteomics. SuSiE files are downloaded, and the ±1 Mb cis window of the full summary
  statistics is read remotely by tabix over HTTPS.
- **Coverage.** 28 of 75 candidates have a probe (48 probes); 20 probes have a credible set.
- **Tests.** `coloc.bf_bf` on pQTL CS × GWAS CS, plus `coloc.abf` on the window. Priors as in step 03.
- **No MR on these data.** The pQTL samples are a subset of FinnGen, so MR would be biased by sample
  overlap. The colocalisation is unaffected.

### 09. Spatial transcriptomics (`09_spatial_*.py`)

- **Zones** (`09_spatial_visium.py`, GSE206391).
  - Per spot: log1p(CP10k).
  - Thirteen marker signatures: basal, suprabasal and cornified epidermis, fibroblasts, endothelium,
    immune infiltrate, T cells, myeloid/DC, mast cells, melanocytes, sweat gland, Th2, Th17. Each signature
    is the mean of within-section z-scores of 4-5 canonical markers.
  - Localisation is the Spearman partial correlation (controlling for spot depth) between the gene and each
    signature, averaged over the sections where the gene is detected in >= 20 spots.
  - Melanocyte and sweat-gland signatures are sparse and co-localise with the basal layer, so they are
    excluded from the top call.
  - Disease is assigned per patient. Patients that appear only on mixed-disease slides are excluded.
- **Lesional vs non-lesional.**
  - Pseudobulk log2 CPM per patient, paired t-test (GSE206391, GSE197023, GSE202011).
  - Welch t-test for GSE225475, which is unpaired.
  - Replicate sections are averaged.
- **CosMx 6K** (GSE314158).
  - Kidney and liver reference cores on the TMA are excluded, leaving 116 skin FOVs.
  - Control probes are excluded from cell totals.
  - Cells are typed by signature z-score; cells below 0.5 are "unassigned".
  - A probe is `cosmx_reliable` if its mean count is > 3× the negative-probe background. Near-background
    probes show an artefactual uniform L vs NL shift that tracks cell depth.
- **Xenium.** Healthy skin, 2 sections. Graph-based clusters are labelled by marker signatures. Only 3
  candidates are in the panel (IL1RL1, IL2RA, CCR7).
- **Deconvolution, main: RCTD** (spacexr 2.2.1; `09_spatial_rctd_prep.py`, `09d_deconv_rctd.R`,
  `09_spatial_rctd_compare.py`).
  - Reference: Reynolds 2021 raw counts. Fine labels are merged into 16 types: basal and differentiated
    keratinocytes, fibroblasts, vascular and lymphatic endothelium, pericytes, melanocytes, Schwann cells,
    T helper, T cytotoxic, Treg, NK/ILC, macrophages, dendritic cells, Langerhans cells, mast cells.
    1,000 cells are sampled per type (seed 0).
  - Genes: the top 300 per type by log2FC (CP10k >= 0.5), plus the candidates, restricted to genes present
    in both Visium datasets: 3,046 genes. RCTD then selects 1,534 DE genes itself.
  - Run in `doublet_mode = "full"`, one section at a time, so the platform effect is fitted per section.
    Spots with fewer than 100 UMI are dropped.
  - Sections: the 40 sections from AD and psoriasis patients with both lesional and non-lesional biopsies.
    - GSE206391: 4 AD and 3 psoriasis patients.
    - GSE197023: 6 AD pairs.
    - 26,731 spots in total.
  - Resources: 1 core, 1.9 GB peak, 105 min. A 4-core run under the same cap exhausted system memory on the
    15 GB laptop.
- **Deconvolution, sensitivity: NNLS** (`09_spatial_deconv.py`). An independent RCTD-like implementation
  with the same reference cells.
  - Markers: 900 genes; per type, CP10k >= 0.5 and log2FC >= 1.5 vs the mean of the other types, top 60.
  - Platform effect: fit the bulk composition by NNLS, then scale each gene by observed / fitted, clipped
    to [0.1, 10].
  - Spots: NNLS on marker count fractions, rows weighted by 1/√(bulk expression).
  - Applied to all GSE206391 sections and the GSE197023 lesional / non-lesional sections. Spots need >= 50
    marker counts.
- **Downstream statistics** (identical for both methods):
  - composition per section, and lesional vs non-lesional paired over patients;
  - per gene: depth-partial Spearman correlation with each type's weight across spots, and the top type;
  - lesional vs non-lesional of the gene inside spots where its top type has weight >= 0.3.

  The two methods are compared on the 18,851 spots both retain.

### 10. Integrated score (`10_scoring.py`)

The ranked set per disease is the coloc.bf_bf candidates (tier1 or tier2), plus tier3-only colocalised
genes, plus IL13, OVOL1 and PPP6R1 where they have PP.H4 >= 0.5 for that disease. Each component is scaled
to [0, 1]:

| Component | Weight | Rule |
|---|---|---|
| genetics | 0.30 | Max PP.H4 over tier1/2 contexts. Tier3-only genes get 0.5 × PP.H4. Ubiquitous eQTL: × 0.5. |
| MR + pQTL | 0.20 | Mean of two parts. **MR part:** 1 if FDR < 0.05 and robust (>= 2 SNPs, random-effects p < 0.05, not imprecise); 0.5 if significant but a single SNP or not robust; 0.25 if pQTL colocalisation points to distinct variants (H3 > 0.5 and H4 < 0.5). **pQTL part:** max pQTL PP.H4. |
| scRNA | 0.15 | 0.5 × expressed in skin, plus 0.5 × up in lesional skin for that disease. |
| spatial | 0.15 | **Change part (half):** 1 if up at p < 0.05 in at least one Visium set with mean log2FC > 0; 0.5 if mean log2FC > 0.3 or significantly down; 0 otherwise. **Localisation part (half):** 1 if detected in >= 1% of spots in epidermis or infiltrate; 0.5 in dermis or vessels; 0 if not detected. |
| druggability | 0.20 | 1 if a direct, non-withdrawn clinical drug has a matching action; else 0.7 if structurally tractable (SM and/or AB); else 0.3. |

- **Direction for the druggability rule.**
  - Inhibitors and antagonists match by default, as is appropriate for an inflammatory disease.
  - An agonist matches only if robust MR (MR part = 1) shows the protein is protective. Single-SNP or
    unconfirmed MR never flips the direction. This is why IL18RAP's nominally protective single-SNP
    estimate does not make the agonist count.
- **Safety.** LOEUF < 0.35 is reported as a safety flag, not a penalty.
- **Missing data.** A component that was not measured scores 0, and the `not_measured` column records it.
- **Sensitivity analysis.** Three alternative weightings:
  - genetics only;
  - without druggability (other weights renormalised);
  - equal weights.

  For each, the rank change and the overlap of the top 10 with the default are reported.

## Results

Full tables are in `results/`, and all of them are collected in `results/coloc_v2_report.xlsx`.

### Top 15, atopic dermatitis

| # | gene | score | genetics | MR+pQTL | scRNA | spatial | druggability | rank: genetics only / no druggability / equal | notes |
|---|---|---|---|---|---|---|---|---|---|
| 1 | IL2RA | 0.79 | 0.99 | 0.17 | 1.00 | 0.75 | 1.00 | 10 / 4 / 1 | single-SNP MR; pQTL coloc H3 |
| 2 | IL18R1 | 0.76 | 0.92 | 0.96 | 0.50 | 0.50 | 0.70 | 23 / 1 / 3 | only clinical drug is an agonist |
| 3 | CCR7 | 0.74 | 1.00 | 0.00 | 1.00 | 1.00 | 0.70 | 6 / 3 / 2 | up in lesions in 3 Visium sets |
| 4 | IL1RL1 | 0.72 | 0.92 | 0.86 | 0.50 | 0.00 | 1.00 | 25 / 9 / 6 | astegolimab: AD phase 2 (2022) missed primary endpoint |
| 5 | ARRDC1 | 0.66 | 1.00 | 0.00 | 1.00 | 0.50 | 0.70 | 1 / 7 / 7 | |
| 6 | AP5B1 | 0.66 | 1.00 | 0.00 | 1.00 | 1.00 | 0.30 | 1 / 2 / 4 | |
| 7 | SMARCE1 | 0.65 | 0.84 | 0.00 | 1.00 | 0.75 | 0.70 | 34 / 11 / 5 | |
| 8 | IL18RAP | 0.64 | 0.91 | 0.36 | 1.00 | 0.00 | 0.70 | 26 / 13 / 12 | |
| 9 | CHP1 | 0.62 | 0.85 | 0.01 | 0.50 | 1.00 | 0.70 | 33 / 16 / 8 | |
| 10 | ZNF652 | 0.62 | 0.98 | 0.00 | 1.00 | 0.75 | 0.30 | 11 / 5 / 10 | |
| 11 | SATB1 | 0.62 | 0.96 | 0.02 | 1.00 | 0.75 | 0.30 | 15 / 6 / 9 | LOEUF < 0.35 |
| 12 | LRRC32 | 0.61 | 0.92 | 0.01 | 1.00 | 0.25 | 0.70 | 21 / 18 / 13 | |
| 13 | NFKBIA | 0.61 | 0.80 | 0.01 | 1.00 | 0.50 | 0.70 | 36 / 19 / 11 | |
| 14 | FLG | 0.59 | 1.00 | 0.00 | 0.50 | 0.50 | 0.70 | 1 / 21 / 19 | |
| 15 | PPP6R1 | 0.58 | 1.00 | 0.00 | 1.00 | 0.50 | 0.30 | 8 / 8 / 14 | |

### Top 15, psoriasis

| # | gene | score | genetics | MR+pQTL | scRNA | spatial | druggability | rank: genetics only / no druggability / equal | notes |
|---|---|---|---|---|---|---|---|---|---|
| 1 | PPIF | 0.72 | 0.92 | 0.01 | 1.00 | 1.00 | 0.70 | 8 / 1 / 1 | |
| 2 | TUBG1 | 0.70 | 0.88 | 0.00 | 1.00 | 1.00 | 0.70 | 15 / 2 / 2 | |
| 3 | HSD17B1 | 0.63 | 0.88 | 0.01 | 0.50 | 1.00 | 0.70 | 14 / 4 / 3 | |
| 4 | CCDC88B | 0.63 | 1.00 | 0.00 | 0.50 | 0.75 | 0.70 | 1 / 5 / 9 | |
| 5 | ELMO1 | 0.62 | 0.98 | 0.01 | 0.50 | 0.75 | 0.70 | 3 / 6 / 10 | |
| 6 | RNF114 | 0.62 | 0.85 | 0.01 | 1.00 | 0.50 | 0.70 | 21 / 8 / 4 | |
| 7 | PLEKHH3 | 0.62 | 0.85 | 0.00 | 1.00 | 0.50 | 0.70 | 19 / 9 / 5 | |
| 8 | STAT2 | 0.62 | 0.83 | 0.01 | 0.50 | 1.00 | 0.70 | 26 / 10 / 6 | |
| 9 | TNFAIP3 | 0.60 | 0.89 | 0.26 | 1.00 | 0.50 | 0.30 | 12 / 3 / 8 | protective MR (PAV instrument); LOEUF < 0.35 |
| 10 | BCKDK | 0.60 | 0.90 | 0.00 | 0.50 | 0.75 | 0.70 | 10 / 14 / 11 | |
| 11 | IL23R | 0.57 | 0.93 | 0.01 | 1.00 | 0.00 | 0.70 | 7 / 19 / 13 | barely detected in Visium |
| 12 | RGS14 | 0.55 | 0.50 | 0.01 | 1.00 | 0.75 | 0.70 | 33 / 21 / 7 | |
| 13 | TUBG2 | 0.54 | 0.86 | 0.00 | 1.00 | 0.50 | 0.30 | 17 / 7 / 12 | |
| 14 | PRSS36 | 0.54 | 0.83 | 0.00 | 0.50 | 0.50 | 0.70 | 24 / 23 / 18 | |
| 15 | CNPY2 | 0.54 | 0.82 | 0.01 | 0.50 | 0.50 | 0.70 | 27 / 24 / 17 | |

### Sensitivity to the weights (overlap of the top 10 with the default)

| | genetics only | no druggability | equal weights |
|---|---|---|---|
| AD | 4 / 10 | 7 / 10 | 9 / 10 |
| Psoriasis | 4 / 10 | 9 / 10 | 9 / 10 |

**Genetics only.** The interleukin receptors (IL18R1, IL1RL1, IL18RAP) leave the AD top 10, and FLG,
OVOL1, PPP6R1 and BRSK1 enter. Protein-level evidence and druggability are what lift the receptors, while
pure colocalisation strength favours other genes.

### Protein-level evidence (AD)

| gene | cis-MR (best source) | pQTL coloc PP.H4 (FinnGen) | interpretation |
|---|---|---|---|
| IL18R1 | OR 1.24 per SD, p = 1e-35, 8 SNPs (UKB-PPP) | 0.92 (3 probes) | causal, colocalised |
| IL1RL1 | OR 1.07, p = 9e-12, 2 SNPs (deCODE) | 0.72 Olink / 0.53 SomaScan | likely causal |
| IL2RA | OR 2.95, single SNP (deCODE) | 0.08, H3 dominates | distinct variants: not supported |
| IL18RAP | OR 0.62, single SNP (deCODE) | 0.23 | unresolved; shares the cis region with IL18R1 |

### Spatial

- **Up in lesions in several datasets:** CCR7 (both diseases), PPIF, TUBG1, HSD17B1 and OVOL1 (psoriasis).
- **Down:** GATA3, SATB1, ZNF652, STMN3, ELMO1.
- **Deconvolution (RCTD).** Lesional sections have more differentiated-keratinocyte RNA:
  - AD: +0.17, p = 0.002, 10 pairs;
  - psoriasis: +0.35, p = 0.08, 3 pairs.

  AD lesions also have less basal-keratinocyte RNA (−0.06, p = 0.04) and less fibroblast RNA (−0.08,
  p = 0.05). This is the epidermal thickening that partly drives bulk lesional vs non-lesional differences.
- **GATA3 within differentiated keratinocytes.** GATA3 stays lower in lesions even inside spots dominated
  by differentiated keratinocytes (RCTD: AD −0.66, p = 0.005; psoriasis −1.85, p = 0.001). Its loss is
  therefore not only a composition effect. FLG behaves the same way in psoriasis (−2.4, p = 0.03).
- **Gene-to-cell-type assignment** (top type by spot-level correlation):

  | gene | RCTD | NNLS |
  |---|---|---|
  | CCR7 | dendritic cells | dendritic cells |
  | IL2RA | dendritic cells | dendritic cells |
  | FLG, OVOL1, PPIF, GATA3, TUBG1 | differentiated keratinocytes | differentiated keratinocytes |
  | IL18R1 | mast cells (weak, r = 0.07) | mast cells (weak) |

  IL1RL1, IL23R and IL18RAP are detected in too few spots to assign. CCR7 and IL2RA most likely mark
  mature (migratory) dendritic cells and the T cells around them.
- **RCTD vs NNLS.**
  - Per-spot weights agree well for abundant types: fibroblasts r = 0.95, differentiated keratinocytes
    0.89, pericytes 0.86, vascular endothelium 0.77, basal keratinocytes 0.74.
  - They agree poorly for T, NK and ILC cells (r = 0.20-0.28), which NNLS assigns almost no RNA.
  - The keratinocyte and fibroblast lesional vs non-lesional shifts and every gene-to-cell-type assignment
    above agree between the methods.
  - The two methods disagree for TNFAIP3 (weak correlations, 0.04-0.05) and for immune-cell shifts in
    psoriasis. RCTD finds less T helper and T cytotoxic RNA in lesions (p = 0.03 and 0.005, 3 pairs);
    NNLS finds no change.

![Expression maps, AD](results/figures/spatial_AD_maps.png)
![RCTD, AD](results/figures/deconv_rctd_maps_AD.png)
![RCTD vs NNLS](results/figures/deconv_rctd_vs_nnls.png)

## Limitations

- **Colocalisation.**
  - CLPP (first pass) is sensitive to PIP calibration.
  - `coloc.bf_bf` assumes the SuSiE components are correctly separated in both studies, and fails when a
    signal is split differently in the GWAS and the eQTL study.
  - The tier3 screen still relies on CLPP.
- **Missing cell types.** There are no keratinocyte, fibroblast or skin-resident T-cell eQTL. Genes acting
  in the epidermis can be missed. IL13 is the clearest example: a validated AD target with eQTL support only
  in testis.
- **Unequal power across eQTL contexts.** INTERVAL blood (n = 4,729) has far more power than GTEx skin
  (n = 668-802) or the smaller OneK1K cell types, so blood-driven colocalisations are over-represented.
- **pQTL data.** FinnGen pQTL samples are small (619 / 828), so absence of colocalisation is weak evidence.
  Only 11 of 75 candidates have a cis-pQTL instrument. Plasma levels may not reflect activity in skin.
  A PAV instrument can change assay binding rather than protein level.
- **Neighbouring genes.** IL18R1/IL18RAP and IL1RL1 share a cis region, so neither cis-MR nor colocalisation
  fully separates them.
- **Visium.**
  - Bulk L vs NL differences partly reflect tissue composition.
  - Paired n is small: 4 AD and 3 psoriasis pairs in the main dataset.
  - Many immune genes are below detection.
  - Deconvolved immune fractions are small (1-2% of RNA per T-cell type). They depend on the method
    (RCTD vs NNLS, r = 0.2-0.5 for lymphocytes) and, for NNLS, on the gene weighting. They are used to rank
    cell types within a gene, not as cell counts. Weights are fractions of RNA, not of cells.
- **scRNA screen.** "Up in lesional" uses nominal p < 0.05 without multiple-testing correction.
- **Druggability.**
  - Clinical outcomes that Open Targets does not encode (`clinical_note`) are entered by hand from the
    literature and should be checked before citing.
  - Open Targets changes identifiers between releases (disease IDs moved from EFO to MONDO during this
    work) and changes its API.
  - The cached API responses document the version used.
- **Ancestry.** FinnGen is Finnish and the eQTL resources are mostly European, so results may not transfer
  to other ancestries.
- **Scope.** The score is a prioritisation heuristic, not a probability of success. Missing data count as
  absence of support.

## Reproducibility

```bash
conda env create -f environment.yml && conda activate adprio
Rscript -e 'install.packages(c("coloc", "data.table", "remotes", "pals", "fields"))'
Rscript -e 'remotes::install_github("dmcable/spacexr", auth_token = NULL, build_vignettes = FALSE)'
cp config.example.yaml config.yaml     # set data_dir (about 80 GB free space)
make data                              # downloads public inputs listed in data/manifest.txt
make all                               # steps 01-10 + Excel report
```

- **Download check.** `make data` stops with an error if any file still fails its size or MD5 check after
  one fresh re-download (log: `download.log` in the data directory). `bash tests/test_dl_list.sh` tests
  this offline.
- **Parallel runs.** `make -j all` is safe: the Makefile orders the steps (genetics, coloc, then the
  downstream steps, then score and report).
- **Hardware used.** A laptop with 15 GB RAM, no swap, and data on a USB flash drive.
- **Memory cap.** Every heavy step runs under `scripts/run_limited.sh`, a systemd user scope with a hard
  6 GB cap. Without systemd, run `make all RUN=`.
- **Peak memory.**
  - eQTL lbf preparation for the 8 GB INTERVAL parquet: 0.6 GB.
  - `coloc.bf_bf`: up to 3.6 GB.
  - CosMx: 3.5 GB.
  - NNLS deconvolution: 1.6 GB.
  - RCTD on 1 core: 1.9 GB.
  - Everything else: under 1 GB.
- **Runtime.**
  - Downloads take several hours.
  - The coloc step takes minutes per eQTL dataset.
  - Spatial analyses take minutes per dataset.
  - RCTD takes about 105 min for 40 sections on one core.
  - Druggability needs network access; its responses are cached.
- **Committed metadata.** Small sample-metadata files used by the scripts are in `work/`: GEO sample
  annotation, CosMx FOV map and pQTL probe lists. All other intermediates are rebuilt.

## Repository layout

```
scripts/                 analysis steps 01-10 (Python, R) + run_limited.sh + config.py
scripts/download/        download helpers (manifest downloader, FinnGen pQTL windows, Xenium extraction, optional deCODE)
data/manifest.txt        every downloaded file: target folder, URL, size
results/                 derived tables (TSV), Excel report, figures/
work/                    intermediates (git-ignored) and committed sample metadata
Makefile, environment.yml, R-packages.txt, config.example.yaml
```

## Acknowledgements and data licences

The code is released under the MIT licence (`LICENSE`). The data belong to their sources and are not
redistributed here, except as derived summary tables. Use of each dataset is subject to its original terms.

- **FinnGen.** We want to acknowledge the participants and investigators of the FinnGen study. Summary
  statistics release R13 and the FinnGen proteomics release 2023_03_02 were used.
- **eQTL Catalogue** (Kerimov et al. 2021, *Nat Genet*; release r8), including the GTEx, OneK1K, INTERVAL
  and MAGE datasets it reprocesses.
- **The Genotype-Tissue Expression (GTEx) Project** was supported by the Common Fund of the Office of the
  Director of the National Institutes of Health, and by NCI, NHGRI, NHLBI, NIDA, NIMH and NINDS.
  GTEx v10 SuSiE eQTL results were used.
- **UK Biobank Pharma Proteomics Project:** Sun et al. 2023, *Nature* 622:329-338. This research used
  published summary results; no individual-level UK Biobank data were accessed.
- **deCODE genetics:** Ferkingstad et al. 2021, *Nat Genet* 53:1712-1721 (published supplementary tables only).
- **Skin single-cell atlases:**
  - Reynolds et al. 2021, *Science* 371:eaba6500;
  - the Broad AD skin atlas, via CZ CELLxGENE Discover.
- **Spatial datasets:**
  - Schäbitz et al. 2022 (GSE206391);
  - Mitamura et al. 2023 (GSE197023);
  - Castillo et al. 2023 (GSE202011);
  - Ma et al. 2023 (GSE225475);
  - the authors of GSE314158 (CosMx 6K);
  - 10x Genomics (Xenium healthy skin demo data).
- **Open Targets Platform** (Ochoa et al.; data CC0) and **gnomAD** (Chen et al. 2024, *Nature*).
- **Software:** coloc (Wallace; Giambartolomei et al.), SuSiE (Wang et al.), polars, pandas, scipy, h5py,
  anndata, pysam, matplotlib.

## Citation

If you use this code, cite the repository:

```
ad-psoriasis-target-prioritization (2026). Genetics-first target prioritisation for atopic dermatitis and
psoriasis. https://github.com/algird42/ad-psoriasis-target-prioritization
```

Cite the original data sources listed above for any use of their data.
