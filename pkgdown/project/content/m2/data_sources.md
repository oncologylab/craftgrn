_Last updated 2026-12-04: Module 2 benchmark after fill rounds 3-9 (401 perturbation rows, 399 ranked). Source files:_ `episcope_test/benchmark_tf_targets_module2/benchmark/Module2_data_sources.md` _(file paths per source) and_ `benchmark/tables/te_rows_build_source.csv` _(build source of each truth-expansion row) (base for the supplementary table). Organism: human = hg38, mouse = mm10; counts for both are written "human; mouse". "Not verified" = not yet confirmed from project files._

## 1. Overview

| Item | Count (human; mouse) | Note |
| --- | --- | --- |
| Perturbation rows | 316; 85 (401) | 399 ranked; HPAFII FOXA1 OE and Panc1 FOXA2 KO removed by user decision |
| TFs with a perturbation row | 140; 60 (181) | – |
| Rank groups | 17 | per project / assay; loose ChIP-match sets in their own groups |
| Truth-expansion rows (rounds 1 and 2) | 356 ranked, 157 TFs, 312 studies | processed data only, no raw RNA reads |
| Direct-effect truth sets (EXPERIMENTAL) | 14; 1 (15 sets, 10 TFs) | one value per TF in summaries |
| ChIP experiments staged for truth-expansion rows | 6,040 | from the Module 1 ChIP catalogue |

## 2. Truth sets: original benchmark rows

| Source | Data type | Organism | Used for | Scale (rows; ranked) | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| Replogle et al. 2022, genome-wide Perturb-seq | CRISPRi Perturb-seq, pseudobulk vs non-targeting (K562) | human | group Perturb-seq K562 | 45; 16 | figshare 20029387 |
| Nadig et al., essential-gene Perturb-seq | CRISPRi Perturb-seq (HepG2) | human | group Perturb-seq HepG2 | 28; 18 | GEO GSE264667 |
| ENCODE knockdown / knockout RNA-seq | CRISPRi 44, CRISPR KO 10, shRNA 2 (K562 50, HepG2 6) | human | shown flagged only (group fails the ChIP sanity check) | 56 (50 TFs); 0 | ENCODE ENCSR accessions |
| In-house hPDAC (nutrient-stress project) | CRISPRi, siRNA, CRISPR KO, OE (AsPC1, HPAFII, Panc1) | human | group hPDAC | 6; 4 (HNF4A, KLF5, SOX9, HNF4G) | unpublished |
| In-house ccRCC | shRNA: EPAS1 (HIF2A), JUN family, TEAD1 (786-O) | human | group ccRCC | 5; 5 | unpublished |
| In-house HMGA2 | shRNA KD, OE, 3' BRB-seq (PDAC lines 6516 / 5462; HPAFII) | human / mouse | shown flagged only (group fails sanity check) | 20; 0 | unpublished |
| GSE192390 T cells | CRISPR KO of BATF, IRF4 | mouse | sanity check only | 2; not scored | GEO GSE192390 |
| GSE192390 fibroblasts | dox-inducible OE of BATF, IRF4, RUNX3, TBX21 (NIH3T3) | mouse | shown flagged only | 4; 0 | GEO GSE192390 (sub-series not verified) |

## 3. Truth sets: direct-effect sets (EXPERIMENTAL)

| Source | Data type | Organism | Used for | Scale | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| MYC degron (Muhar et al. 2018) | AID degron, SLAM-seq (K562) | human | direct-effect set | 1 set | GEO GSE100708 |
| NR3C1 dexamethasone | dexamethasone 1 h, RNA-seq (A549) | human | direct-effect set | 1 set | ENCODE ENCSR656FIH vs ENCSR632DQP |
| ESR1 estradiol | estradiol 10 min, GRO-seq (MCF-7) | human | direct-effect set | 1 set | GEO GSE27463 |
| ZFX siRNA | siRNA, RNA-seq (MCF-7) | human | direct-effect set | 1 set | ENCODE ENCSR005AHI vs ENCSR783OQM |
| IRF4 siRNA | siRNA (LCL GM19238) | human | direct-effect set | 1 set | GEO GSE50588 |
| HSF1 stress time courses | heat shock / arsenite / celastrol, PRO-seq (MCF-7, K562) | human | direct-effect sets | 4 sets | GEO GSE209687, GSE89230, GSE96869 |
| CTCF degron | auxin degron 6 h, RNA-seq (HCT116) | human | direct-effect set | 1 set | GEO GSE186111 |
| NFE2L2 sulforaphane | sulforaphane 3 h, RNA-seq (HepG2) | human | direct-effect set | 1 set | ArrayExpress E-MTAB-12858 |
| TP53 Nutlin-3a | Nutlin-3a 4 h, RNA-seq (A549, HepG2, MCF-7) | human | direct-effect sets | 3 sets | GEO GSE278979 |
| EOMES degron | dTAG degron 6 h, RNA-seq (trophoblast stem cells) | mouse | direct-effect set | 1 set | GEO GSE276261 |

## 4. Truth sets: truth expansion (rounds 1 and 2)

Processed data only, re-analysed with DESeq2 where counts were available.

| Source | Data type | Organism | Used for | Scale (ranked rows; TFs; studies) | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| GPSAdb | DE tables (log2FC, p) | human | truth-expansion rows | 165; 84; 141 | GPSAdb dataset IDs (release 2026.10.22) |
| PerturbAtlas | gene counts | human / mouse | truth-expansion rows | 93; 71 rows (164); 101 TFs; 146 studies | PerturbAtlas IDs; NAR 2025, PMID 39351872 |
| ARCHS4 v2 | uniform gene counts by GSM | human / mouse | truth-expansion rows | 9; 12 rows (21); 19 TFs; 20 studies | maayanlab.cloud/archs4 |
| ENCODE | gene quantifications | human | truth-expansion rows | 4; 4; 4 | ENCSR231PWH, ENCSR989GNV, ENCSR916PCG, ENCSR701TVL |
| GEO supplementary files | submitter count tables | mouse | truth-expansion rows | 2; 1; 2 | GEO GSE212646, GSE214615 |

## 5. TF binding (ChIP-seq / CUT&Tag)

Every method takes the TF's real ChIP-bound peaks; peak-matched other TFs of the same cell (at least 3 per row) give the random-TF control.

| Source | Data type | Organism | Used for | Scale | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| ENCODE TF ChIP-seq | IDR peaks (IDR <= 0.2, top 50k) | human | Perturb-seq and ENCODE rows | 695 experiments, 350 TFs, 11 cell lines | encodeproject.org |
| ChIP-Atlas (Module 1 ChIP catalogue) | peaks (MACS2 q 1e-5) | human / mouse | truth-expansion rows | 4,697 experiments | chip-atlas.dbcls.jp |
| ENCODE portal (Module 1 ChIP catalogue) | peaks | human / mouse | truth-expansion rows | 675 experiments | encodeproject.org |
| ReMap 2022 | peaks | human / mouse | truth-expansion rows | 372 experiments | remap.univ-amu.fr |
| GTRD | peaks | human / mouse | truth-expansion rows | 274 experiments | gtrd.biouml.org |
| GEO submitter peaks | peaks | human / mouse | truth-expansion rows | 15 experiments | GEO GSM |
| GEO raw reads, processed by us (ChIP-Atlas-like pipeline) | peaks | human / mouse | truth-expansion rows | 7 experiments | SRA SRX |
| In-house nutrient ChIP-seq | peaks (Panc1 and other PDAC lines) | human | hPDAC rows | 7 TFs | unpublished |
| In-house ccRCC CUT&Tag | peaks (786-O) | human | ccRCC rows | 5 TFs | unpublished |
| In-house HMGA2 CUT&Tag | peaks (5462; Panc1) | human / mouse | HMGA2 rows | 1; 1 sets | unpublished |
| GSE192390 / GSE192386 ChIP | peaks (T cells) | mouse | T cell / NIH3T3 rows | 4 TFs | GEO GSE192386, GSE192390 |
| Direct-effect ChIP | peaks | human | direct-effect sets | TP53, NR3C1 (7 ENCODE experiments), HSF1 | GEO GSE86164, ENCODE, GEO GSE209687 |

## 6. Chromatin and other regulatory inputs

| Source | Data type | Organism | Used for | Scale | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| ENCODE 11-line set (K562, HCT116, A549, WTC11, HepG2, GM12878, IMR-90, GM23338, PC-3, MCF-7, Panc1) | ATAC-seq + total RNA-seq | human | peak universe; ATAC-weighted and ABC-style scores; sample-variation methods; CraftGRN, GRaNIE, CellOracle, SCENIC+ | 11 baseline samples | ENCODE (accession list not yet compiled) |
| In-house nutrient project | ATAC + RNA (PDAC lines) | human | hPDAC correlations | 17 matched conditions | unpublished |
| In-house ccRCC | ATAC + RNA | human | ccRCC correlations | 20 conditions | unpublished |
| GSE192390 (+ GSE192385 ATAC) | ATAC + RNA | mouse | T cell / fibroblast correlations | 20 T cell, 64 fibroblast samples | GEO GSE192385, GSE192390 |
| ChIP-Atlas / ENCODE open chromatin (Module 1 catalogue) | ATAC / DNase peaks | human / mouse | peak universe of truth-expansion rows | about 559 experiments | ChIP-Atlas SRX, ENCODE |
| ENCODE histone marks | H3K27ac, H3K4me1 signal | human | H3K27ac-weighted, ABC-style and E2G features | ENCODE lines | ENCODE (accession list not yet compiled) |
| ChIP-Atlas bigWigs | H3K27ac and TF signal | human / mouse | truth-expansion rows (fill round 3) | 1 experiment per cell | ChIP-Atlas SRX |
| ENCODE in situ Hi-C loops | loop calls (K562, HepG2) | human | Hi-C ABC, E2G feature | 2 cell lines | ENCFF757IIX, ENCFF463OJZ |
| ATAC footprints | TF footprint scores | human | footprint methods | 11 ENCODE lines | footprinting tool / version not verified |
| JASPAR 2024 CORE vertebrates | motif matrices | human / mouse | motif-weighted methods | per TF | jaspar.elixir.no |

## 7. Enhancer-gene resources

| Source | Data type | Organism | Used for | Scale | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| ENCODE-rE2G (DNase-only model) | enhancer-gene probabilities | human | E07 and methods built on it | 26 cell types | ENCODE portal; Gschwind et al. |
| ENCODE-rE2G thresholded links | enhancer-gene links in all biosamples | human | E12 | 1,458 files | ENCODE portal |
| scE2G | multiome predictions (K562) | human | E08 (K562 only) | 1 file | Sheth, Qiu et al. 2025 |
| EPCrisprBenchmark training_K562 (Gasperini 2019, Fulco 2019 / Nasser 2021, Schraivogel 2020) | CRISPRi enhancer-gene pairs | human | training of the E2G-style models M26-M28, M32-M41 | 10,356 pairs (471 positive); 1,782 used after filters | github.com/EngreitzLab/CRISPR_comparison; Gschwind et al. 2025 |
| ABC model (not run as a tool) | – | – | 'ABC-style' scores are this benchmark's own code | – | Activity by Contact Model (ABC; github.com/broadinstitute/ABC-Enhancer-Gene-Prediction) |

## 8. Sequence model

| Source | Data type | Organism | Used for | Scale | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| AlphaGenome 2 (API) | predicted TF ChIP tracks | human / mouse | E13, E02, W7 / W8, ChIP-free binding | E13 on 276 of 399 rows (103 via a fixed panel of other cells); E02 on 53 rows | AlphaGenome API (model version not recorded) |

E13 uses the own-cell AG2 condition where it exists, otherwise the maximum over K562 / HepG2 / GM12878 (mouse: MEL / CH12.LX / ES-E14), flagged. Rows whose track was in AlphaGenome training are flagged. AlphaGenome 1 was removed from Module 2 on 2026-12-04.

## 9. Published GRN tools run as comparators

| Source | Data type | Organism | Used for | Scale (rows scored) | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| CraftGRN Module 2 linker 0.1.7 | footprints in ChIP-bound peaks + project ATAC / RNA | human | E01 (and E02, E03, E11, E12) | 60 | this package |
| Taiji 1.3.0 | cell ATAC peaks + RNA; ChIP sites as TF sites | human | E04 | 60 | github.com/Taiji-pipeline |
| GRaNIE 1.14.0 | project ATAC + RNA; ChIP peaks as TF sites | human | E05 | 60 | Bioconductor GRaNIE |
| CellOracle 0.18.0 | base GRN from ChIP peaks; bulk samples | human | E09 | 17 | github.com/morris-lab/CellOracle |
| SCENIC+ 1.0a2 (pycisTopic 2.0a0, pycistarget 1.2.0, arboreto 0.1.6) | bulk samples as cells; ChIP cistromes | human | E10 | 6 | github.com/aertslab/scenicplus |

## 10. RNA reference data (EXPERIMENTAL RNA-data methods)

| Source | Data type | Organism | Used for | Scale | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| ARCHS4 v2 (2026-11-06 release) | uniform gene counts; bulk only (single-cell probability < 0.5), >= 5 million reads, every benchmark study excluded | human / mouse | R2 co-expression, R3 features | 50,000; 50,000 samples (from 626,641; 545,458 eligible) | maayanlab.cloud/archs4 |
| Perturbation tables from other studies | per-gene effect tables; the scored study is always excluded | human / mouse | R1 perturbation prior, R3 | 747; 212 tables (959), 313 factors, 736 studies | GPSAdb, PerturbAtlas, ARCHS4, GEO |
| Baseline RNA of the row's cell | TPM | human / mouse | expression control, R4 | per project | ENCODE, in-house, GEO GSE192390 |

## 11. Annotation

| Source | Data type | Organism | Used for | Scale | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| Genome assemblies and UCSC liftOver chains | hg38 (GRCh38), mm10; chain files | human / mouse | all coordinates (hg19 peaks lifted to hg38) | – | hgdownload.soe.ucsc.edu |
| GENCODE v29 | gene annotation | human | TSS and gene bodies | – | gencodegenes.org |
| EnsDb.Mmusculus.v79 | gene annotation | mouse | TSS and gene bodies | – | Bioconductor |
| CraftGRN TF list (HGNC / MGI symbols, MGI homology) | TF list, orthology | human / mouse | TF identity; mouse to human TF names | – | this package; informatics.jax.org |
| Cellosaurus | cell-line names | human / mouse | cell-line name matching | – | cellosaurus.org |

## Checked but not used

*   KnockTF v2 (Zenodo 7035528), PerturBase, GEO E-utilities search and recount3: used only to find candidate datasets; no kept truth set was built from them.
*   PerturbSeq.db: unreachable.
*   AlphaGenome 1: used until 2026-12-04 (E06, AG-KO, first E02); removed and replaced by AlphaGenome 2.

## Still to add before the paper

*   Accessions for the in-house datasets (hPDAC, ccRCC, HMGA2) once deposited.
*   Exact GSE192390 sub-series for the T cell KO and NIH3T3 OE samples.
*   ENCODE accession lists for the 11-line ATAC / RNA, the histone tracks and the 695 TF ChIP files (in project tables, not yet compiled).
*   Footprinting tool / version; AlphaGenome 2 model version.
*   Citations for GPSAdb, KnockTF 2.0, PerturBase, ARCHS4, Nadig et al., ENCODE-rE2G, Taiji, GRaNIE, CellOracle and SCENIC+.

## Change log

*   2026-12-04: first version; reformatted to the shared Module 1 / Module 2 template (6-column source tables, overview counts).
