_Last updated 2026-12-07. Source: Box_ `thesis_project/manuscript/module3_condition_clustering_consensus_network/README.txt` _and the project READMEs; code_ `R/module3_network_steps.R`_,_ `inst/python/craftgrn_*.py`_._

## 1. Overview

| Item | Description |
| --- | --- |
| Task | Find gene programmes (clusters of TFs and targets) shared across conditions and how their activity changes between conditions. |
| Input | Per-condition TF -> target graphs from Module 2: TF-footprint r, TF-target r, footprint-target r and expression cutoffs. |
| Edges | Unweighted: every retained TF -> target edge = 1 ("binary" in file names). |
| Step1 | Per condition: Leiden RB-Config, gamma chosen per condition by a sweep (target 50-500 clusters), multiple starts aligned into vote fractions. |
| Step2 | Soft gene-level EM consensus over linked Step1 clusters; soft memberships for TFs and targets; L1 / L2 are descriptive merges. |
| K rule | Screen: all seeds converged, 20-150 clusters, largest < 20%, tiny < 10%; among K passing, one-SE of the best held-out loss, then highest AMI. |
| Pathways | Local enrichly, network-gene universe, primary cluster gene sets, seven HPAFII libraries (T cells add ImmuneSigDB), adjusted p <= 0.05, >= 3 genes, round-robin display. |
| Outputs | Step1 / parameter sweep / K selection / Step2 QC PDFs; interactive consensus HTML with expression and edge activity per condition pair. |

## 2. Main runs

| Project | Graph rule (TF-FP / TF-target / FP-target r) | Gamma | K range -> K | Iterations | Largest consensus cluster | Status |
| --- | --- | --- | --- | --- | --- | --- |
| PANC1 | .5 / .5 / .3, expression > 10 | 4.7-5 | 20-100 -> 25 | 40,000 | 6.7% | main |
| AsPC1 | .5 / .5 / .3, expression > 10 | 3.3-5 | 20-100 -> 20 | 40,000 | 11.7% | main |
| T cells in vivo | .5 / .3 / .3 (centred), expression > 10 | 4.5-5.2 | 40-100 -> 70 | 40,000 | 15.9% | main |
| T cells in vitro | .6 / .6 / .3 (pooled), expression > 10 | per condition | 40-100 -> 55 | - | - | exploratory |
| HPAFII run_085 | .5 / .5 / .3, expression > 10 | - | - | - | - | reference, protected |
