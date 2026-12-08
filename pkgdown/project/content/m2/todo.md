_Working list; changes all the time. Open items are unticked. A finished item is ticked and gets a one-line result. Once its conclusion is discussed and agreed, the conclusion moves to Agreed decisions below and the item is removed from this list._

* [ ] For R1/2/3 series, try to include more TFs to see how much we can support but do not limited ourself by available ChIP and benchmark perturbation RNA-seq, to see in real word case scenario how much TFs can support?
* [ ] New: per TF, ATAC to target gene prediction model
  * [ ] Step 1: establish comprehensive enhancer-to-target connections across a broad spectrum of cell/tissue types: Take ATAC you have downloaded and run rE2G if not covered by Encode-rE2G
  * [ ] Step 2: train a model that use X: (1) ATAC-rE2rG enhancer-to-target predictions from step 1, (2) TF ChIP or predicted TFBS from module 1, (3) motif (optional); Y: (1) ARCHS4 co-expression database, (2) perturbation RNA-seq (with or without Perturb-seq) of any cell type **if available**
  * [ ] Step 3: new ATAC and RNA as input

## A. Per-TF HTML

* [x] Let the method ranking list beside each TF's panels be sorted by any column (high to low is enough). Result: click Comb., AUROC, AUPRC, bal. Sp. or n; the order applies to every TF.
* [x] Add a summary plot of all methods below the per-TF sections. Result: one row per method, each dot = one TF, panels for combined score / AUROC / AUPRC / balanced Spearman; click a panel title to sort; click a dot to open that TF.

## B. RNA-data methods

* [ ] Model variant evaluation (R1-R4). Result: R1 / R2 pass with a TF-agnostic gain, R3a / R3b pass with a TF-specific gain, R4 fails (Model cards, section 3).
* [ ] Confirm whether the RNA models are based on E2G, on GB, or are purely RNA models. Result: R3b is a GB model, R3a a logistic model, neither E2G nor purely RNA (details below; moves to Agreed decisions once agreed).

Details of the RNA model answer:

*   R3a = M29 retrained. M29 is an L2 logistic regression trained on our own perturbation data.
*   R3b = M30 retrained. M30 is a gradient-boosting (GB) model trained on the same data.
*   Training: the original benchmark perturbation rows (as for M29 / M30, hyperparameters by nested cross-validation); scored on the newer truth-expansion rows. No study of a scored row is used in training.
*   Features: the M01-M25 scores (ChIP-bound peaks x distance, ChIP signal, motif, footprints, ATAC, H3K27ac, ABC-style, and the RNA correlations M20-M25), plus two new RNA features: the R1 perturbation prior and the R2 ARCHS4 co-expression.
*   Neither is an E2G model: the E2G models (M26-M28, ENCODE-rE2G) are trained on K562 CRISPRi enhancer screens and are not used.
*   Neither is purely RNA: both still need the TF's ChIP-bound peaks. The purely RNA methods are R1 and R2, and their gain is TF-agnostic.

## C. More data

* [ ] Use Paperclip to look for more RNA-seq perturbation data for Module 2.
* [ ] Check ARCHS4 again: can it cover every TF in the Module 2 benchmark, in every tissue / cell type where we use it? Goal: when users run predictions on their own data, ARCHS4 can stand in for TFs that are not expressed in their dataset and give tissue-specific information. Result: yes for most: 220 of 237 human and 68 of 72 mouse TF x cell pairs have enough matched ARCHS4 samples with the TF expressed; every benchmark TF is in ARCHS4 (details below).

Notes on Paperclip:

*   Paperclip searches full-text papers (PubMed Central, bioRxiv / medRxiv, arXiv), abstracts, patents and trials. It finds papers, not data files: candidate GEO series found through it still go through our truth-set QC.

Notes on ARCHS4:

*   R2 currently uses ARCHS4 co-expression computed over all samples (a random 50,000 bulk samples), not per tissue. A tissue-specific version is new and needs its own test.
*   In our benchmark R2's gain was TF-agnostic: co-expression with a random TF scored as high as with the real TF. ARCHS4 may still help rank generally responsive genes, but the benchmark does not show TF-specific help.
*   Coverage check (2026-12-04, ARCHS4 release of 2026-11-06, the one R2 uses). A TF x cell pair counts as supported when >= 50 matched bulk samples from >= 3 studies exist and the TF is expressed (CPM >= 1) in at least half of them. Human: 220 of 237 pairs supported (140 TFs, 80 cells); mouse: 68 of 72 (61 TFs, 29 cells).
*   TF barely expressed in the cell (human, 6 pairs): ESR1 in MDA-MB-231, GATA3 in THP-1, FOSL1 in LNCaP, NKX2-5 in hESC, MYC in SK-N-BE(2), HLF in 786-O.
*   Too few samples (human, 7 pairs): FOXA1 in MDA-MB-134-VI, HAND1 in HUES64, IRF4 in KMS-27, POU2F3 in COR-L311 (10-49 samples); MITF in 501A, FOXA2 in NCI-H889, HAND2 in LAN-5 (under 10).
*   Cells that cannot be matched reliably (4 human, 4 mouse pairs): human iPS cells and mouse pancreas, spleen and white fat, because many samples under those names are derived or sorted cells.
*   This shows that tissue-matched co-expression is possible for most pairs; it does not show that it would help. Evidence: `CraftGRN_review/24_Module2_diagnostics/Module2_diagnostics_ARCHS4_coverage_EXPERIMENTAL.pdf`.
