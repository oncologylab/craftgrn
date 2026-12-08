_Working list; changes all the time. Open items are unticked. A finished item is ticked and gets a one-line result. Once its conclusion is discussed and agreed, the conclusion moves to Agreed decisions below and the item is removed from this list._

## A. Main results (PANC1, AsPC1)

* [x] Report expression for PANC1 / AsPC1 = median-of-ratios within each cell line, from raw counts; update QC and HTML. Result: done; QC PDFs and HTML of the main runs use it.
* [x] Promote the unweighted-edge runs to main and rerun with 40,000 EM iterations. Result: PANC1 K25 (largest consensus cluster 6.7%), AsPC1 K20 (11.7%); weighted results moved to archive.
* [x] Graph_Structure_Comparison: add histograms. Result: full distributions, Lorenz curves and per-dataset medians; all datasets now sit near HPAFII (19-34 edges per node).
* [x] Similar conditions not clustering together: find out why. Result: PANC1 conditions group by nutrient (R2 about 0.4) more than by RNA batch (about 0.1); RNA normalization before Modules 1-2 changes little; batch and nutrient are partly aligned in the design.
* [x] Skewed expression and contradicting expression vs edge score. Result: a few-percent condition-wide footprint shift summed over many edges; fixed by footprint normalization + mean per edge (see C).
* [x] Edge-weight variants, using HPAFII to test which works best. Result: unweighted edges give the cleanest Step1 in HPAFII, PANC1, AsPC1 and T cells.
* [x] Fix "Before clustering - Directed network similarity" (differed from the HPAFII Step1 QC). Result: integer gene IDs were looked up as text; fixed in every project; a second page shows the clustering weights when they differ from the input network.
* [x] A simple deterministic way to choose K. Result: fixed screen (all seeds converged, 20-150 clusters, largest < 20%, tiny < 10%), then one-SE held-out loss, then highest AMI; the rule and pass / fail per K are printed on page 1 of Consensus_K_Selection_QC.pdf.

## B. T cells (GSE192390)

* [x] Module 3 without mixing in vitro and in vivo. Result: separate consensus models; in vivo is the main result, in vitro (2 conditions) is exploratory.
* [x] Network cutoff for T cells. Result: r .6/.6/.3 on pooled correlations; r .5/.3/.3 on the cell-type-centred correlations used by the main result.
* [x] Why the in vivo half-ring giant cluster and near-identical TF memberships. Result: Modules 1-2 pooled T cells and fibroblasts (64 of 84 samples fibroblast), so the fibroblast programme formed its own block.
* [x] EXPERIMENTAL fixes: fibroblast-gene filter (hides the problem) and within-cell-type centred Modules 1-2. Result: centred r .5/.3/.3 promoted to main, 40,000 iterations, K70, all K converged, largest consensus cluster 15.9%.
* [x] All edge-weight options for T cells. Result: done for in vitro (raw / max / median / quantile, per-condition gamma and fixed gamma 3.5); in vivo variants of the pooled run are in archive.
* [x] T-cell pathway databases. Result: seven HPAFII libraries plus ImmuneSigDB (new `pathway_databases` argument of `find_functional_modules()`).

## C. Interactive HTML

* [x] TF expression and activity panel looked skewed vs 10% FBS. Result: users can now choose footprint scores (original, median-of-ratios, quantile, log2 ratio; normalized per cell line) and TF edges (sum or mean per edge).
* [x] Balanced default and cluster activity agreement. Result: default Quantile + Mean per edge (PANC1 balance 0.26 -> 0.06, expression agreement 0.12 -> 0.24); all 24 HTML reports on Box rebuilt and checked in a browser.

## D. Code and data

* [x] Local server copy identical to the Box folder (archives excluded). Result: two-way check 0 differences over 36,270 files.
* [ ] Commit the Module 3 code changes (network QC, browser export, HTML options, `pathway_databases`) to main.
* [ ] Decide whether unweighted edges become the package default.
* [ ] Fix project.yaml for the pipeline (two `topic_method` values, no `topic_k`).
* [ ] ENCODE Module 1 benchmark: handled on the Module 1 tab.
