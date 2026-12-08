_Last updated 2026-12-04: data freeze after batch 5. Source files:_ `episcope_test/tfbs_chip_catalogue/training_set/rows.csv` _(md5 30f26a2e) and_ `catalogue_{hg38,mm10}.parquet` _(every experiment with accession, all databases it appears in, peak-file URL, md5, download date, peak caller, TF label source, QC tier, training yes / no with the reason; base for the supplementary table). Human = hg38, mouse = mm10. A training row = one TF ChIP experiment paired with open-chromatin data of the same cells._

## 1. Overview

| Item | Human | Mouse |
| --- | --- | --- |
| TF ChIP experiments collected (catalogue, every source) | 79,841 | 58,164 |
| Factors in the catalogue / TF-list TFs among them | 2,414 / 1,424 | 1,341 / 662 |
| Cell types / GEO series in the catalogue | 2,222 / 6,414 | 1,478 / 2,098 |
| Training rows | 3,736 | 1,306 |
| Factors / cell types with training rows | 705 / 540 | 301 / 223 |

## 2. TF binding (ChIP-seq, CUT&RUN, CUT&Tag, ChIP-exo)

An experiment found in several databases is one catalogue line; "in catalogue" counts every database that lists it. Training rows are counted once, under their primary source.

| Source | Data type | Organism | Used for | Scale: in catalogue / training rows (human; mouse) | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| ChIP-Atlas | Peaks, MACS2 q 1e-5 (ChIP-Atlas pipeline) | human / mouse | training rows | 63,690 / 2,153; 50,396 / 1,089 | chip-atlas.dbcls.jp (SRX) |
| ENCODE portal | Peaks, ENCODE TF pipeline (SPP, IDR-ranked) | human / mouse | training rows; ENCODE test benchmark | 5,982 / 772; 291 / 37 | encodeproject.org (ENCSR / ENCFF) |
| GTRD | Peaks, GTRD uniform pipeline (MACS2) | human / mouse | training rows | 19,487 / 82; 14,656 / 35 | gtrd.biouml.org |
| ReMap 2022 | Peaks, ReMap uniform pipeline (MACS2) | human / mouse | training rows | 12,325 / 166; 8,247 / 39 | remap.univ-amu.fr |
| Raw reads processed by us (GEO / ENA) | Peaks, bowtie2 + MACS3 q 1e-5, no control (ChIP-Atlas-like, validated against ChIP-Atlas) | human / mouse | training rows | – / 440; – / 26 (catalogue lines are counted under GEO) | GEO GSM, SRA SRX |
| GEO submitter peak files | Peaks, submitter's own caller | human / mouse | catalogue only (group failed the usability test) | 10,639 / 0; 4,749 / 0 | GEO GSM |
| Cistrome DB v3.0 | Peaks, ChiLin pipeline (MACS2) | human / mouse | a few training rows (flagged) | 80; 77 | cistrome.org |
| Codebook / GRECO-BIT | Peaks (HEK293, tagged TFs) | human | catalogue only (group failed the usability test) | 913 / 0 | GEO GSE280165 |
| In-house (our lab) | Peaks | human / mouse | training rows; in-house test benchmarks | 119 / 118; 25 / 25 | unpublished |

## 3. Open chromatin and histone marks

| Source | Data type | Organism | Used for | Scale: training rows (human; mouse) | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| ChIP-Atlas (+ raw reads processed by us) | ATAC-seq / DNase-seq peaks of the same cells | human / mouse | ATAC input | 2,594; 1,207 | chip-atlas.dbcls.jp (SRX) |
| ENCODE portal | ATAC-seq / DNase-seq of the same biosample | human / mouse | ATAC input for ENCODE ChIP rows | 771; 2 | encodeproject.org |
| In-house | ATAC-seq of the same samples | human / mouse | ATAC input for in-house rows | 118; 25 | unpublished |
| ChIP-Atlas, GEO, Cistrome DB v3.0 | Other same-cell open chromatin, or H3K27ac regions only | human / mouse | ATAC or H3K27ac input | 253; 72 | IDs in the row's oc_ids |
| ChIP-Atlas | H3K27ac ChIP-seq of the same cells | human / mouse | H3K27ac input | 832; 292 | chip-atlas.dbcls.jp (SRX) |
| ChIP-Atlas, ENCODE, in-house | H3K27me3, H3K9me3 | human / mouse | Step 1 repressive-mark test only (not in final models) | – | SRX / ENCSR |

One ATAC experiment is paired with each ChIP, chosen from metadata only: same study and condition first, then baseline, then the most peaks. Each row records how closely the ChIP and ATAC cells match (exact cell line, Cellosaurus synonym, reviewed related cell, same tissue in the same study, ...).

## 4. Held-out test benchmarks

| Benchmark | Organism | Cells | Test rows | TFs | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| ENCODE | human | A549, GM12878, GM23338, HCT116, HepG2, IMR-90, K562, MCF-7, PC-3, Panc1, WTC11 | 690 | 347 | encodeproject.org |
| Nutrient (human PDAC lines) | human | AsPC1, HPAF-II, Panc1 under nutrient conditions | 77 | 16 | unpublished |
| ccRCC | human | 786-O, A498, PDX lines XP296 / XP374 under drugs | 37 | 8 | unpublished |
| Human PDAC lines | human | HPAF-II, MIA PaCa-2, Panc1 | 6 | 6 | unpublished |
| T cells | mouse | Primary T cells | 14 | 6 | GEO GSE192390 |
| Mouse PDAC | mouse | PDAC lines incl. a TGF-beta time course | 11 | 6 | unpublished |

## 5. Motifs, reference model and annotation

| Source | Data type | Organism | Used for | Scale | Accession / URL |
| --- | --- | --- | --- | --- | --- |
| HOCOMOCO v13 (H13CORE, primary matrix per TF) | Motif matrices | human / mouse | motif feature | 3,572 human / 1,265 mouse training rows | HOCOMOCO v13 |
| JASPAR 2024 | Motif matrices | human / mouse | motif feature where HOCOMOCO has none | 66 / 41 rows | jaspar.elixir.no |
| De novo motifs (ours) | Motifs learned from the training ChIP inside each fold | human | TFs without a database motif | 98 rows, 82 models | this project |
| AlphaGenome 2 | Predicted CHIP_TF tracks (API) | human / mouse | reference box; optional fallback (tier 5) | 771 / 47 factors | AlphaGenome API |
| TF list (TF_simplified.txt) | 1,639 human TFs (HGNC symbol + DNA-binding domain) | human | which factors count as TFs | 1,639 | project file |
| MGI homology | Human-mouse orthologs | mouse | mouse TF list; ortholog motifs | – | informatics.jax.org |
| Cellosaurus | Cell-line synonyms | human / mouse | ChIP-ATAC cell matching | – | cellosaurus.org |
| GRCh38 (no-alt analysis set), mm10 | Genome assemblies | human / mouse | all coordinates and sequences | – | GCA_000001405.15; GRCm38 |
| UCSC liftOver chains | hg19 → hg38, mm9 → mm10 | human / mouse | older submitter peak files | – | hgdownload.soe.ucsc.edu |
| refTSS | TSS sets (hg19, hg38) | human | genome-assembly check of new peak files | – | refTSS |
| ENCODE blacklist | Problem regions | human / mouse | QC flag W4 | – | encodeproject.org |

## 6. Checked but not used

*   ATACdb and single-cell ATAC atlases: checked against our open-chromatin sources; they added no usable pairs.
*   GEO submitter peak files and Codebook-only experiments: kept in the catalogue; these groups failed the pre-written usability test.
*   ChIP where the treatment acts on the TF itself (knockout, knockdown, degradation, dox-induced or over-expressed TF): excluded from training.

## Still to add before the paper

*   Supplementary table file built by a script from the catalogue (one line per experiment), rebuilt after each install.
*   Accessions for the in-house datasets (Nutrient, ccRCC, human and mouse PDAC) once deposited.
*   ChIP-Atlas, GTRD and ReMap download dates per source (stored per experiment; a one-line summary for the methods).
*   AlphaGenome 2 model version.
*   Citations for ChIP-Atlas, ENCODE, GTRD, ReMap 2022, Cistrome DB, Codebook / GRECO-BIT, HOCOMOCO v13, JASPAR 2024, AlphaGenome, Cellosaurus, refTSS and the ENCODE blacklist.

## Change log

*   2026-12-04: first version, at the data freeze after batch 5.
